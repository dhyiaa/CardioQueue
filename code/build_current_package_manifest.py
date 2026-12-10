"""Inventory only the current manuscript and cited aggregate submission files."""
import csv
import hashlib
from pathlib import Path
import re
from package_config import SUPPLEMENTARY_TABLES, MAIN_FIGURES, SUPPLEMENTARY_FIGURES

ROOT=Path(__file__).resolve().parents[1]

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    rows=[]
    def add(kind,label,relative,note=''):
        path=ROOT/relative
        assert path.exists(),path
        rows.append(dict(kind=kind,label=label,path=relative,sha256=sha(path),note=note))
    for name in ('MS.md','MS.docx','SI.md','SI.docx'):
        add('manuscript',name,name,'Author-review draft; verification markers retained')
    for number,source,note in (
        (1,'Table_1_input_categories.tsv','226-input definition'),
        (4,'Table_2_benchmark_and_ablation.tsv','Main manuscript displays CardioQueue row only; ablation in S8'),
        (3,'Table_S17_resolved_vus_binary_test.tsv','Main manuscript displays CardioQueue row only; ablation in SI'),
        (2,'Table_S14_2020_bidirectional_queue.tsv','Main manuscript displays 226 high-P/LP and low-B/LB recovery'),
        (5,'Table_5_original_budget_comparisons.tsv','Leading 2020 historical fit; both fixed simple baselines at 5000 records')):
        add('main_table_source',f'Table {number}',f'tables/{source}',note)
    for number in range(1,SUPPLEMENTARY_TABLES+1):
        paths=list((ROOT/'tables').glob(f'Table_S{number}_*.tsv'))
        assert len(paths)==1,(number,paths)
        add('supplementary_table',f'Table S{number}',str(paths[0].relative_to(ROOT)))
    for name in ('MS.md','SI.md'):
        text=(ROOT/name).read_text()
        matches=re.findall(r'!\[([^\]]+)\]\((figures/[^)]+\.png)\)',text)
        assert len(matches)==(MAIN_FIGURES if name=='MS.md' else SUPPLEMENTARY_FIGURES)
        for index,(_,relative) in enumerate(matches,1):
            label=f'Figure {index}' if name=='MS.md' else f'Figure S{index}'
            add('main_figure' if name=='MS.md' else 'supplementary_figure',label,relative)
            add('figure_pdf',label,relative[:-4]+'.pdf','Vector display')
            if (ROOT/(relative[:-4]+'.svg')).exists():
                add('figure_svg',label,relative[:-4]+'.svg','Editable vector display')
    add('combined_figures','All current figures','figures/ALL_FIGURES.pdf','8 main + 21 supplementary, 29 pages')
    for number,filename in ((1,'Additional_file_1.docx'),(2,'Additional_file_2.zip')):
        add('additional_file',f'Additional file {number}',f'submission_bmc/{filename}','BMC supporting file; author-review package')
    for relative in ('MS.citations.md','SI.citations.md','references/cardioqueue.csl.json',
                     'references/citation_registry.json','references/additional_bibliography.json','references/bmc-medical-genomics.csl','references/biomed-central.csl'):
        add('citation_source',Path(relative).name,relative,'Verified structured bibliography and citeproc source')
    output=ROOT/'analysis/CURRENT_PACKAGE_MANIFEST.tsv'
    with output.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=['kind','label','path','sha256','note'],delimiter='\t')
        writer.writeheader();writer.writerows(rows)
    print(f'Current package: {len(rows)} source/output records with SHA-256 hashes')

if __name__=='__main__':main()
