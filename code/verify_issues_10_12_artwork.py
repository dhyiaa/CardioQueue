"""Verify final-size issues 10/12 artwork; older figure redesign is out of scope."""
from pathlib import Path
import json
import pymupdf
from verify_figure_style import png_dpi
P=Path(__file__).resolve().parents[1];results=[]
for stem in ['Figure_S16_2020_eligibility_flow','Figure_S17_historical_gene_errors','Figure_S18_benchmark_gene_errors','Figure_S19_consequence_errors']:
 q=json.loads((P/'figures_final'/f'{stem}.qa.json').read_text());assert not q['text_pairs_overlapping'] and not q['text_outside_canvas'];assert q['minimum_text_pt']>=6
 assert min(png_dpi(P/'figures'/f'{stem}.png'))>=599.9
 for ext in ['png','pdf','svg']:assert (P/'figures'/f'{stem}.{ext}').read_bytes()==(P/'figures_final'/f'{stem}.{ext}').read_bytes()
 d=pymupdf.open(P/'figures'/f'{stem}.pdf');assert len(d)==1;assert abs(d[0].rect.width*25.4/72-q['width_mm'])<.01;assert abs(d[0].rect.height*25.4/72-q['height_mm'])<.01;fonts=[]
 for f in d[0].get_fonts():
  blob=d.extract_font(f[0]);assert blob[3],(stem,f);fonts.append(f[3])
 results.append(dict(stem=stem,width_mm=q['width_mm'],height_mm=q['height_mm'],minimum_text_pt=q['minimum_text_pt'],embedded_fonts=fonts,overlaps=0,outside_canvas=0,dpi_min=round(min(png_dpi(P/'figures'/f'{stem}.png')),2)))
(P/'analysis/issues_10_12/ARTWORK_VERIFICATION.json').write_text(json.dumps(results,indent=2)+'\n')
print('Four new figures: matching active/final exports, 600 dpi, embedded fonts, final-size geometry, 6-point minimum, zero detected text overlap/overflow')
# Optional full accessibility previews, restricted to these four new displays.
if '--accessibility' in __import__('sys').argv:
 import sys
 sys.path.insert(0,str(P/'figures_src'))
 import qa_artwork
 qa_artwork.STEMS=[r['stem'] for r in results]
 qa_artwork.Q=P/'analysis/issues_10_12/artwork_qa';qa_artwork.Q.mkdir(exist_ok=True)
 qa_artwork.main()
