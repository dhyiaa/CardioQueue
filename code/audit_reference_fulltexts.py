"""Retrieve open-access PMC full texts for a local claim-level citation audit.

Full articles stay in a temporary cache; only status/provenance is saved in the
project. Bibliography edits remain explicit in the citation-aware manuscripts.
"""
import concurrent.futures
import hashlib
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[1]
CACHE=Path('/tmp/cardioqueue-reference-fulltext')

def retrieve(item):
    n,pmcid,doi=item
    url=f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML'
    path=CACHE/f'ref_{n:02d}_{pmcid}.xml'
    try:
        if not path.exists():
            p=subprocess.run(['curl','-fsSL','--retry','1','--max-time','30',url],capture_output=True,check=True)
            xml=ET.fromstring(p.stdout)
            assert xml.tag=='article'
            path.write_bytes(p.stdout)
        xml=ET.parse(path).getroot()
        dois=[x.text.lower() for x in xml.findall('./front/article-meta/article-id') if x.get('pub-id-type')=='doi']
        assert doi.lower() in dois,(doi,dois)
        return {'number':n,'pmcid':pmcid,'doi':doi,'url':url,'status':'retrieved DOI-matched full text',
                'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'cache_path':str(path)}
    except Exception as error:
        return {'number':n,'pmcid':pmcid,'doi':doi,'url':url,'status':'unavailable','error':str(error)}

def main():
    CACHE.mkdir(exist_ok=True)
    refs=json.loads((ROOT/'references/original_reference_inventory.json').read_text())
    eligible=[];unavailable=[]
    for item in refs:
        n=item['number']
        if n==22:continue
        data=json.loads((ROOT/f'references/metadata/ref_{n:02d}_epmc.json').read_text())['resultList']['result']
        ep=next(x for x in data if x.get('doi','').lower()==item['doi'].lower())
        if ep.get('pmcid') and ep.get('isOpenAccess')=='Y':eligible.append((n,ep['pmcid'],item['doi']))
        else:unavailable.append({'number':n,'doi':item['doi'],'status':'not available through OA PMC API; use publisher/abstract source'})
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:result=list(pool.map(retrieve,eligible))
    result=sorted(result+unavailable,key=lambda x:x['number'])
    (ROOT/'references/fulltext_access_audit.json').write_text(json.dumps(result,indent=2)+'\n')
    for row in result:print(row['number'],row['status'])

if __name__=='__main__':main()
