"""Package the existing SI and serialize verified aggregates for BMC submission.

Uses csv for lossless delimiter conversion only; no analysis or spreadsheet editing.
"""
import csv
import hashlib
import io
from pathlib import Path
import shutil
import zipfile
from package_config import SUPPLEMENTARY_TABLES

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'submission_bmc'

def main():
    OUT.mkdir(exist_ok=True)
    shutil.copyfile(ROOT / 'SI.docx', OUT / 'Additional_file_1.docx')
    inventory = []
    archive = OUT / 'Additional_file_2.zip'
    with zipfile.ZipFile(archive, 'w', compression=zipfile.ZIP_DEFLATED) as package:
        for number in range(1, SUPPLEMENTARY_TABLES+1):
            sources = list((ROOT / 'tables').glob(f'Table_S{number}_*.tsv'))
            assert len(sources) == 1, number
            source = sources[0]
            with source.open(newline='', encoding='utf-8') as stream:
                original = list(csv.reader(stream, delimiter='\t'))
            buffer = io.StringIO(newline='')
            csv.writer(buffer, lineterminator='\n').writerows(original)
            data = buffer.getvalue().encode('utf-8')
            assert list(csv.reader(io.StringIO(data.decode('utf-8'), newline=''))) == original
            name = source.with_suffix('.csv').name
            package.writestr(name, data)
            inventory.append([f'Table S{number}', name, source.name, str(len(original)-1), str(len(original[0])), hashlib.sha256(data).hexdigest()])
        buffer = io.StringIO(newline='')
        writer = csv.writer(buffer, lineterminator='\n')
        writer.writerow(['table', 'csv_file', 'source_tsv', 'data_rows', 'columns', 'csv_sha256'])
        writer.writerows(inventory)
        package.writestr('INVENTORY.csv', buffer.getvalue())
        package.writestr('README.txt',
            'CardioQueue: Additional file 2\n'
            f'Complete supplementary aggregate Tables S1-S{SUPPLEMENTARY_TABLES} in UTF-8 CSV format.\n'
            'Table descriptions, denominators and limitations are in Additional file 1.\n'
            'INVENTORY.csv records original filenames, dimensions and CSV checksums.\n'
            'Values and column names are preserved without numerical recalculation.\n'
            'Empty cells remain empty. Frozen analysis labels retain their provenance names.\n'
            'No participant-linked data or row-level variant predictions are included.\n')
    with zipfile.ZipFile(archive) as package:
        assert package.testzip() is None
        assert len(package.namelist()) == SUPPLEMENTARY_TABLES+2
        for row in inventory:
            assert hashlib.sha256(package.read(row[1])).hexdigest() == row[-1]
    assert all(path.stat().st_size < 20_000_000 for path in (OUT/'Additional_file_1.docx', archive))
    print(f'Additional files packaged: SI Word document and {len(inventory)} losslessly verified CSV tables')

if __name__ == '__main__':
    main()
