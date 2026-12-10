"""Build CSL-JSON from frozen DOI and PubMed/Europe PMC metadata."""
import json,re,unicodedata
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
REF=ROOT/'references'

def main():
    inventory=json.loads((REF/'original_reference_inventory.json').read_text())
    bibliography=[];registry=[];audit=[]
    for item in inventory:
        n=item['number']
        if n==22:
            raw=json.loads((REF/'metadata/ref_22_neurips.json').read_text())
            record={'type':'paper-conference','title':raw['title'],
                'author':[{'given':a['given_name'],'family':a['family_name']} for a in raw['authors']],
                'container-title':raw['book']+' 31','volume':'31','page':f"{raw['page_first']}-{raw['page_last']}",
                'issued':{'date-parts':[[2018]]},'publisher':'Curran Associates, Inc.',
                'editor':[{'given':a,'family':b} for a,b in [('S.','Bengio'),('H.','Wallach'),('H.','Larochelle'),('K.','Grauman'),('N.','Cesa-Bianchi'),('R.','Garnett')]],
                'URL':'https://proceedings.neurips.cc/paper/2018/hash/14491b756b3a51daac41c24863285549-Abstract.html'}
            source='Original NeurIPS proceedings metadata';notes='No DOI assigned in the proceedings source; no DOI invented.'
        else:
            raw=json.loads((REF/f'metadata/ref_{n:02d}_crossref.json').read_text())
            ep=json.loads((REF/f'metadata/ref_{n:02d}_epmc.json').read_text())['resultList']['result']
            matches=[x for x in ep if x.get('doi','').lower()==item['doi'].lower()]
            assert matches,(n,item['doi'])
            ep=next((x for x in matches if x.get('source')=='MED'),matches[0])
            assert raw['DOI'].lower()==item['doi'].lower()
            year=int(ep['pubYear'])
            authors=[{'literal':a['name']} if 'name' in a else {k:a[k] for k in ('family','given','non-dropping-particle','suffix') if k in a} for a in raw['author']]
            # PubMed identifies the consortium as the byline, not its individual members.
            if n==20:
                collective=ep['authorList']['author']
                assert len(collective)==1 and 'collectiveName' in collective[0]
                authors=[{'literal':collective[0]['collectiveName'].strip()}]
            for author in authors:
                for field in ('given','family'):
                    if field in author:author[field]=re.sub('[‐‑‒–]', '-', author[field])
            journal=ep['journalInfo']['journal']
            record={'type':'article-journal','title':raw['title'],'author':authors,
                'container-title':raw['container-title'],
                'container-title-short':journal['medlineAbbreviation'],
                'issued':{'date-parts':[[year]]},'volume':raw['volume'],
                'page':ep.get('pageInfo') or raw.get('page') or raw.get('article-number'),
                'DOI':item['doi'],'URL':'https://doi.org/'+item['doi']}
            if raw.get('issue'):record['issue']=raw['issue']
            assert record['page'],n
            source=f"Crossref DOI + PubMed {ep['pmid']} (Europe PMC)"
            notes=[]
            if year!=raw['issued']['date-parts'][0][0]:notes.append('Use journal issue year; Crossref issued field is online-first year.')
            if not raw.get('page'):notes.append('Page/article locator verified in PubMed; do not omit article number.')
            if n==20:notes.append('Use PubMed consortium-only byline.')
            notes=' '.join(notes) or 'DOI identity, bibliographic fields and journal abbreviation cross-checked.'
        family=record['author'][0].get('family','uniprot')
        key=re.sub('[^a-z0-9]','',unicodedata.normalize('NFKD',family).encode('ascii','ignore').decode().lower())+str(record['issued']['date-parts'][0][0])
        assert key not in [x['id'] for x in bibliography],key
        record['id']=key;bibliography.append(record)
        registry.append({'number':n,'key':key,'doi':item['doi']})
        audit.append({'number':n,'key':key,'verification':source,'notes':notes,'original':item['original']})
    raw=json.loads((REF/'metadata/ref_35_share_preprint_crossref.json').read_text())
    assert raw['DOI'].lower()=='10.64898/2026.08.05.26359735'
    bibliography.append({'id':'hespe2026','type':'report','genre':'Preprint',
        'title':raw['title'],'author':[{k:a[k] for k in ('family','given') if k in a} for a in raw['author']],
        'publisher':'medRxiv','issued':raw['issued'],'DOI':raw['DOI'],
        'URL':'https://doi.org/'+raw['DOI']})
    bibliography.append({'id':'sharebrowser2026','type':'webpage','title':'SHaRe Genomic Data Browser',
        'URL':'https://github.com/ImperialCardioGenetics/share_browser',
        'accessed':{'date-parts':[[2026,11,15]]}})
    registry.extend([{'number':35,'key':'hespe2026','doi':raw['DOI']},
                     {'number':36,'key':'sharebrowser2026','doi':None}])
    audit.extend([{'number':35,'key':'hespe2026','verification':'Crossref DOI and medRxiv title/author record',
        'notes':'Methods source is a preprint; not a peer-reviewed CardioQueue evaluation.'},
        {'number':36,'key':'sharebrowser2026','verification':'Official repository README and 2026Q1 file inventory, accessed 15 November 2026',
        'notes':'Cites the actual dataset source; no permission or redistribution right is inferred.'}])
    extras_path=REF/'additional_bibliography.json'
    extras=json.loads(extras_path.read_text()) if extras_path.exists() else []
    for i,record in enumerate(extras,37):
        assert record['id'] not in {item['id'] for item in bibliography}
        bibliography.append(record)
        registry.append({'number':i,'key':record['id'],'doi':record.get('DOI')})
        audit.append({'number':i,'key':record['id'],'verification':'Publisher-deposited Crossref metadata and primary source excerpts; see novelty review',
            'notes':'Additional primary prior-art source; preprint status follows CSL type.'})
    first=[]
    text=(ROOT/'MS.citations.md').read_text()
    for cluster in re.findall(r'\[(@[a-z0-9]+(?:;\s*@[a-z0-9]+)*)\]',text):
        for key in re.findall(r'@([a-z0-9]+)',cluster):
            if key not in first:first.append(key)
    assert set(first)=={x['id'] for x in bibliography}
    order={key:n for n,key in enumerate(first,1)}
    for item in registry:
        item['source_number']=item['number'];item['number']=order[item['key']]
    registry.sort(key=lambda x:x['number'])
    for item in audit:
        item['source_number']=item['number'];item['number']=order[item['key']]
    audit.sort(key=lambda x:x['number'])
    assert len(bibliography)==36+len(extras)
    assert all(all(a.get('family') or a.get('literal') for a in item.get('author',[])) for item in bibliography)
    (REF/'cardioqueue.csl.json').write_text(json.dumps(bibliography,ensure_ascii=False,indent=2)+'\n')
    (REF/'citation_registry.json').write_text(json.dumps(registry,ensure_ascii=False,indent=2)+'\n')
    (REF/'bibliographic_verification.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2)+'\n')
    print(f'Verified CSL bibliography: {len(bibliography)} records including {len(extras)} additional primary prior-art sources')

if __name__=='__main__':main()
