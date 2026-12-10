"""Render stable-key MS/SI citations with Pandoc citeproc and the journal CSL.

Only citation clusters and reference-list content are substituted. Article layout,
text, figures and tables continue through the existing Word builder.
"""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parents[1]
REF=ROOT/'references'
NUMERIC=re.compile(r'\[([0-9]+(?:\s*[–,-]\s*[0-9]+)*)\]')
KEYED=re.compile(r'\[(@[a-z0-9]+(?:;\s*@[a-z0-9]+)*)\]')
MARKER='<!-- CITEPROC_BIBLIOGRAPHY -->'

def numbers(token):
    vals=[]
    for part in token.split(','):
        ends=re.split('[–-]',part.strip())
        vals.extend(range(int(ends[0]),int(ends[-1])+1))
    return vals

def inline_text(items):
    result=''
    for item in items:
        t=item['t'];c=item.get('c')
        if t=='Str':result+=c
        elif t in ('Space','SoftBreak','LineBreak'):result+=' '
        elif t in ('Emph','Strong','SmallCaps','Superscript','Subscript','Strikeout','Underline'):result+=inline_text(c)
        elif t in ('Span','Cite'):result+=inline_text(c[1])
        elif t in ('Link','Image'):result+=inline_text(c[1])
        elif t=='Quoted':result+='“'+inline_text(c[1])+'”'
        elif t in ('Code','Math'):result+=c[1]
        else:raise ValueError(f'Unsupported bibliography inline: {t}')
    return result

def block_text(blocks):
    result=[]
    for block in blocks:
        if block['t'] in ('Para','Plain'):result.append(inline_text(block['c']))
        elif block['t']=='Div':result.append(block_text(block['c'][1]))
        else:raise ValueError(block['t'])
    return ' '.join(result)

def pandoc_path():
    candidates=[os.environ.get('PANDOC'),shutil.which('pandoc'),'/tmp/cardioqueue-citeproc-runtime/pypandoc/files/pandoc']
    for candidate in candidates:
        if candidate and Path(candidate).is_file():return candidate
    raise SystemExit('Pandoc unavailable. Install Pandoc >=2.11 or set PANDOC to its executable.')

def import_numbered(registry):
    for stem in ('MS','SI'):
        path=ROOT/f'{stem}.md';text=path.read_text()
        before,after=text.split('## References\n',1)
        entries=re.findall(r'^\d+\. .+$',after,re.M)
        assert len(entries)==len(registry)
        pattern=r'(?:^\d+\. .+\n)+'
        after,n=re.subn(pattern,MARKER+'\n',after,count=1,flags=re.M)
        assert n==1
        before=NUMERIC.sub(lambda m:'['+'; '.join('@'+registry[n] for n in numbers(m[1]))+']',before)
        (ROOT/f'{stem}.citations.md').write_text(before+'## References\n'+after)

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--import-numbered',action='store_true')
    args=parser.parse_args()
    records=json.loads((REF/'citation_registry.json').read_text())
    registry={x['number']:x['key'] for x in records}
    if args.import_numbered:import_numbered(registry)
    sources={stem:(ROOT/f'{stem}.citations.md').read_text() for stem in ('MS','SI')}
    clusters=[]
    for text in sources.values():clusters.extend(m[0] for m in KEYED.finditer(text))
    cited={key for cluster in clusters for key in re.findall(r'@([a-z0-9]+)',cluster)}
    assert cited==set(registry.values())
    # Process both documents in one citation context: SI retains main-paper numbers.
    snippet='\n\n'.join(clusters)+'\n\n::: {#refs}\n:::\n'
    executable=pandoc_path()
    command=[executable,'--from=markdown','--to=json','--citeproc',
             '--bibliography='+str(REF/'cardioqueue.csl.json'),'--csl='+str(REF/'biomed-central.csl')]
    process=subprocess.run(command,input=snippet,text=True,capture_output=True,check=True)
    if process.stderr.strip():raise RuntimeError(process.stderr)
    ast=json.loads(process.stdout);rendered=[];entries=[]
    for block in ast['blocks']:
        if block['t']=='Para':
            assert len(block['c'])==1 and block['c'][0]['t']=='Cite'
            rendered.append(inline_text(block['c']))
        elif block['t']=='Div' and block['c'][0][0]=='refs':
            for entry in block['c'][1]:
                assert entry['t']=='Div'
                entries.append((entry['c'][0][0].removeprefix('ref-'),block_text(entry['c'][1])))
    assert len(rendered)==len(clusters)
    assert [key for key,_ in entries]==[registry[n] for n in range(1,len(registry)+1)]
    bib='\n'.join(txt for _,txt in entries)
    mapping=dict(zip(clusters,rendered))
    for stem,text in sources.items():
        assert text.count(MARKER)==1
        result=KEYED.sub(lambda m:mapping[m[0]],text).replace(MARKER,bib)
        assert not KEYED.search(result)
        (ROOT/f'{stem}.md').write_text(result)
    (REF/'citeproc_bibliography.txt').write_text(bib+'\n')
    (REF/'citeproc_run.json').write_text(json.dumps({
        'pandoc_version':subprocess.check_output([executable,'--version'],text=True).splitlines()[0],
        'style':'biomed-central.csl','journal_style':'bmc-medical-genomics.csl',
        'records':len(entries),'citation_cluster_occurrences':len(clusters),
        'shared_ms_si_numbering':True,'warnings':process.stderr,
        'command_arguments':command[1:]},indent=2)+'\n')
    print(f'Pandoc citeproc rendered {len(clusters)} citation clusters and {len(entries)} shared references without warnings')

if __name__=='__main__':main()
