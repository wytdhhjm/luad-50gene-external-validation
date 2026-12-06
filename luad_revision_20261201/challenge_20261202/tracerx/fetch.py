"""Fetch and CRC-check selected members of the author's Zenodo ZIP by byte range."""
from pathlib import Path, PurePosixPath
from concurrent.futures import ThreadPoolExecutor
import argparse
import hashlib
import io
import struct
import time
import zipfile
import zlib
import requests

URL = 'https://zenodo.org/api/records/7819449/files/transcriptomics_scripts_data_20230330.zip/content'
SIZE = 767559124
FILES = [
    '2022-10-17_rsem_tpm_mat.fst', '2022-10-18all_metadata.fst',
    '20221109_TRACERx421_manual_qc_sheet.tsv', '20221109_TRACERx421_all_patient_df.rds',
    '20221109_TRACERx421_all_tumour_df.rds', 'sampleOverview.txt'
]


def read_range(lo, hi):
    for attempt in range(4):
        try:
            r = requests.get(URL + f'?bytes={lo}-{hi}', headers={'Range':f'bytes={lo}-{hi}'}, timeout=(15,70))
            r.raise_for_status()
            assert r.status_code == 206 and r.headers['Content-Range'] == f'bytes {lo}-{hi}/{SIZE}'
            assert len(r.content) == hi-lo+1
            return r.content
        except (requests.RequestException, AssertionError):
            if attempt == 3:
                raise
            time.sleep(2**attempt)


def main(folder):
    folder.mkdir(parents=True, exist_ok=True)
    start = SIZE - 69000
    tail = read_range(start, SIZE-1)
    with zipfile.ZipFile(io.BytesIO(tail)) as archive:
        for key in FILES:
            info, = [f for f in archive.infolist() if PurePosixPath(f.filename).name == key]
            path = folder/key
            if path.is_file() and zlib.crc32(path.read_bytes()) == info.CRC:
                continue
            offset = start + info.header_offset
            header = read_range(offset, offset+29)
            assert header[:4]==b'PK\x03\x04'
            begin = offset + 30 + sum(struct.unpack('<HH',header[26:30]))
            end = begin+info.compress_size
            pieces = [(i,min(i+2_000_000,end)-1) for i in range(begin,end,2_000_000)]
            with ThreadPoolExecutor(4) as pool:
                blob = b''.join(pool.map(lambda x:read_range(*x),pieces))
            data = zlib.decompress(blob,-15) if info.compress_type==8 else blob
            assert len(data)==info.file_size and zlib.crc32(data)==info.CRC
            path.write_bytes(data)
            print(key, len(data), hashlib.sha256(data).hexdigest(), flush=True)


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('cache',type=Path)
    main(p.parse_args().cache)
