"""Rebuild the active 29-figure package from frozen artifacts without fitting."""
from pathlib import Path
import subprocess,sys,shutil,json
ROOT=Path(__file__).resolve().parents[1]
def main():
 subprocess.run([sys.executable,str(ROOT/'figures_src/build_all.py')],check=True)
 subprocess.run([sys.executable,str(ROOT/'figures_src/qa_artwork.py')],check=True)
 for row in json.loads((ROOT/'figures_src/BASELINE_MANIFEST.json').read_text()):
  stem=Path(row['path']).stem
  for ext in ['pdf','svg','png']:shutil.copy2(ROOT/'figures_final'/f'{stem}.{ext}',ROOT/'figures'/f'{stem}.{ext}')
 subprocess.run([sys.executable,str(ROOT/'code/package_issues_10_12.py')],check=True)
 subprocess.run([sys.executable,str(ROOT/'code/package_issues_13_14.py')],check=True)
 print('All 29 current figures rebuilt at final size; no fitting or aggregate changes.')
if __name__=='__main__':main()
