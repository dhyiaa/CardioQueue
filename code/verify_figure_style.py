"""Verify current artwork omits former titles/footnotes and keeps 400-dpi PNGs."""
from pathlib import Path
import ast,json,re,struct
from package_config import MAIN_FIGURES, SUPPLEMENTARY_FIGURES
import pymupdf

ROOT=Path(__file__).resolve().parents[1]
def normalized(text):return re.sub(r'\s+',' ',text).strip()
def png_dpi(path):
    with path.open('rb') as stream:
        assert stream.read(8)==b'\x89PNG\r\n\x1a\n'
        while True:
            n=struct.unpack('>I',stream.read(4))[0];kind=stream.read(4);value=stream.read(n);stream.read(4)
            if kind==b'pHYs':
                x,y,unit=struct.unpack('>IIB',value);assert unit==1;return x*.0254,y*.0254
            assert kind!=b'IEND','Missing resolution metadata'

def main():
    text='\n'.join((ROOT/name).read_text() for name in ['MS.md','SI.md'])
    paths=[ROOT/path for path in re.findall(r'!\[[^\]]*\]\((figures/[^)]+\.png)\)',text)]
    assert len(paths)==MAIN_FIGURES+SUPPLEMENTARY_FIGURES
    paths += list((ROOT/'analysis/secondary_abstention_20261115').glob('Figure_*.png'))
    assert len(paths)==MAIN_FIGURES+SUPPLEMENTARY_FIGURES+2
    former=json.loads((ROOT/'analysis/FIGURE_STYLE_REMOVED_TEXT_20261115.json').read_text())
    banned=[normalized(x['text']) for x in former if len(x['text'])>40]
    for path in paths:
        assert min(png_dpi(path))>=399.9,path
        pdf=pymupdf.open(path.with_suffix('.pdf'));assert len(pdf)==1
        artwork=normalized(pdf[0].get_text())
        assert not any(phrase in artwork for phrase in banned),(path,'Former title/footnote remains')
    for path in (ROOT/'code').glob('*.py'):
        if path.name in ['figure_style.py','verify_figure_style.py']:continue
        tree=ast.parse(path.read_text())
        for node in ast.walk(tree):
            if not isinstance(node,ast.Call) or not isinstance(node.func,ast.Attribute):continue
            assert node.func.attr not in ['suptitle','set_title'],path
            assert not (node.func.attr=='set' and any(k.arg=='title' for k in node.keywords)),path
            assert not (node.func.attr=='text' and isinstance(node.func.value,ast.Name) and node.func.value.id=='fig'),path
            assert node.func.attr!='savefig',(path,'Use the shared publication save function')
    print(f'Figure style verified: {MAIN_FIGURES+SUPPLEMENTARY_FIGURES} current MS/SI + 2 secondary plots, 400-dpi PNGs/vector PDFs, no former titles or prose footnotes; rebuild sources follow the policy.')

if __name__=='__main__':main()
