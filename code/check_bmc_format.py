"""Check BMC-facing text structure, callouts, Word objects and additional files."""
from pathlib import Path
import re
import json
import zipfile
from package_config import MAIN_TABLES, MAIN_FIGURES, SUPPLEMENTARY_TABLES
from docx import Document
from docx.oxml.ns import qn

ROOT=Path(__file__).resolve().parents[1]

def section(text,start,end):
    return re.search(r'^## '+re.escape(start)+r'\n(.*?)^## '+re.escape(end)+r'\n',text,re.M|re.S)[1]

def words(text):
    return len(re.sub(r'^#+.*$','',text,flags=re.M).split())

def citations(token):
    values=[]
    for part in token.split(','):
        ends=re.split('[–-]',part.strip())
        values.extend(range(int(ends[0]),int(ends[-1])+1))
    return values

def main():
    ms=(ROOT/'MS.md').read_text();si=(ROOT/'SI.md').read_text()
    library=json.loads((ROOT/'references/cardioqueue.csl.json').read_text())
    reference_count=len(library)
    by_key={item['id']:item for item in library}
    registry=json.loads((ROOT/'references/citation_registry.json').read_text())
    assert len(by_key)==reference_count and len(registry)==reference_count
    assert [item['number'] for item in registry]==list(range(1,reference_count+1))
    original=json.loads((ROOT/'references/original_reference_inventory.json').read_text())
    dois=[item['DOI'].lower() for item in library if 'DOI' in item]
    assert len(dois)==len(set(dois))
    assert {item['doi'].lower() for item in original if item['doi']} <= set(dois)
    abstract=section(ms,'Abstract','Keywords');body=section(ms,'Background','List of abbreviations')
    assert words(abstract)<=350
    assert re.findall(r'^### (.+)',abstract,re.M)==['Background','Methods','Results','Conclusions']
    assert not re.search(r'\[\d',abstract)
    keyword_count=len(section(ms,'Keywords','Background').strip().split(';'))
    assert 3<=keyword_count<=10
    required=['Background','Methods','Results','Discussion','Conclusions','List of abbreviations','Declarations']
    assert all(f'## {name}\n' in ms for name in required)
    for name in ['Ethics approval and consent to participate','Consent for publication','Availability of data and materials','Competing interests','Funding',"Authors' contributions",'Acknowledgements']:
        assert f'### {name}\n' in ms
    for kind,total in [('Figure',MAIN_FIGURES),('Table',MAIN_TABLES)]:
        order=[]
        for n in re.findall(kind+r' (\d+)',body):
            if n not in order:order.append(n)
        assert order==[str(n) for n in range(1,total+1)],(kind,order)
    seen=[]
    for token in re.findall(r'\[([0-9]+(?:\s*[–,-]\s*[0-9]+)*)\]',ms.split('## References')[0]):
        for n in citations(token):
            if n not in seen:seen.append(n)
    assert seen==list(range(1,reference_count+1)),seen
    refs=lambda text: re.findall(r'^\d+\. (.*)$',text.split('## References\n')[1],re.M)
    assert refs(ms)==refs(si) and len(refs(ms))==reference_count
    for item,entry in zip(registry,refs(ms)):
        record=by_key[item['key']]
        if record.get('DOI'):assert ('https://doi.org/'+record['DOI']).lower() in entry.lower()
        elif record.get('type')=='webpage':assert record['URL'] in entry and 'Accessed' in entry
    assert 'Preprint' in refs(ms)[next(item['number'] for item in registry if item['key']=='hespe2026')-1]
    for name,text in [('MS',ms),('SI',si)]:
        for kind,title in re.findall(r'\*\*((?:Figure|Table) S?\d+)\. (.*?)\*\*',text):
            assert len(title.split())<=15,(kind,title)
        for label,legend in re.findall(r'\*\*(Figure S?\d+)\. [^\n]+?\*\* ([^\n]+)',text):
            assert len(legend.split())<=300,label
        assert not any(re.search(r'\d,\d{3}',line) for line in text.splitlines() if line.startswith('|'))
        doc=Document(ROOT/f'{name}.docx')
        assert all(sec._sectPr.find(qn('w:lnNumType')) is not None for sec in doc.sections)
        assert doc.styles['Normal'].paragraph_format.line_spacing==2
        assert not doc.element.xpath('//w:br[@w:type="page"]')
        assert not doc.element.xpath('//w:pageBreakBefore[@w:val="1"]')
        assert not doc.element.xpath('//w:tcPr/w:shd')
    assert (ROOT/'submission_bmc/Additional_file_1.docx').read_bytes()==(ROOT/'SI.docx').read_bytes()
    for path in (ROOT/'submission_bmc').iterdir():
        assert path.stat().st_size<20_000_000,path
    with zipfile.ZipFile(ROOT/'submission_bmc/Additional_file_2.zip') as archive:
        assert len([n for n in archive.namelist() if n.startswith('Table_S')])==SUPPLEMENTARY_TABLES
        assert archive.testzip() is None
    print(f'BMC format checks passed: abstract {words(abstract)}/350 words; main body {words(body)} words; {keyword_count} keywords; {reference_count} ordered references; 2 additional files')

if __name__=='__main__':main()
