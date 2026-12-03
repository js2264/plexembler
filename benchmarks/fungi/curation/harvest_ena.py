"""Harvest fungal read runs from ENA's portal API into work/ena_*.{json,tsv}.

python3 -I harvest_ena.py <workdir>
"""

import json
import sys
import time
from pathlib import Path

import requests

API = "https://www.ebi.ac.uk/ena/portal/api/search"
WORK = Path(sys.argv[1])

FULL = (
    "run_accession,experiment_accession,study_accession,secondary_study_accession,"
    "sample_accession,secondary_sample_accession,tax_id,scientific_name,strain,isolate,"
    "sub_strain,culture_collection,specimen_voucher,cultivar,variety,sample_alias,sample_title,"
    "library_name,library_strategy,library_source,library_selection,library_layout,"
    "instrument_platform,instrument_model,read_count,base_count,fastq_ftp,fastq_bytes,fastq_md5,"
    "submitted_format,submitted_bytes,submitted_ftp,first_public,center_name,study_title,"
    "experiment_title,restriction_enzyme,hi_c_protocol,library_construction_protocol,"
    "nominal_length,environmental_sample,mating_type"
)
LIMITED = (
    "run_accession,study_accession,sample_accession,secondary_sample_accession,tax_id,"
    "scientific_name,strain,isolate,library_strategy,library_source,library_selection,"
    "library_layout,instrument_platform,instrument_model,read_count,base_count,first_public"
)

HIC_LIKE = (
    'library_name="*hic*" OR library_name="*hi-c*" OR library_name="*hi_c*" OR '
    'library_name="*omnic*" OR library_name="*omni-c*" OR library_name="*arima*" OR '
    'experiment_title="*hi-c*" OR experiment_title="*hic*" OR experiment_title="*omni-c*" OR '
    'experiment_title="*micro-c*" OR experiment_title="*chromatin conformation*" OR '
    'experiment_title="*proximity lig*" OR library_construction_protocol="*hi-c*" OR '
    'library_construction_protocol="*omni-c*" OR library_construction_protocol="*arima*" OR '
    'library_construction_protocol="*proximo*" OR library_construction_protocol="*dovetail*" OR '
    'library_construction_protocol="*chromatin conformation*" OR '
    'library_construction_protocol="*proximity lig*" OR library_selection="Restriction Digest" OR '
    'study_title="*hi-c*" OR sample_title="*hi-c*" OR sample_alias="*hic*"'
)

QUERIES = {
    "ont": ('tax_tree(4751) AND instrument_platform="OXFORD_NANOPORE"', FULL, "json"),
    "hic": ('tax_tree(4751) AND library_strategy="Hi-C"', FULL, "json"),
    "hiclike": (
        f'tax_tree(4751) AND library_strategy!="Hi-C" AND ({HIC_LIKE})',
        FULL,
        "json",
    ),
    "wgs": (
        'tax_tree(4751) AND library_source="GENOMIC" AND library_layout="PAIRED" AND '
        '(instrument_platform="ILLUMINA" OR instrument_platform="BGISEQ" OR '
        'instrument_platform="DNBSEQ" OR instrument_platform="ELEMENT" OR '
        'instrument_platform="ULTIMA")',
        LIMITED,
        "tsv",
    ),
    "rna": (
        'tax_tree(4751) AND library_source="TRANSCRIPTOMIC" AND library_layout="PAIRED" AND '
        '(instrument_platform="ILLUMINA" OR instrument_platform="BGISEQ" OR '
        'instrument_platform="DNBSEQ" OR instrument_platform="ELEMENT")',
        LIMITED,
        "tsv",
    ),
}


def fetch(name: str) -> None:
    query, fields, fmt = QUERIES[name]
    out = WORK / f"ena_{name}.{fmt}"
    for attempt in range(5):
        try:
            with requests.post(
                API,
                data={
                    "result": "read_run",
                    "query": query,
                    "fields": fields,
                    "limit": 0,
                    "format": fmt,
                },
                stream=True,
                timeout=(30, 600),
            ) as r:
                r.raise_for_status()
                tmp = out.with_suffix(out.suffix + ".tmp")
                with tmp.open("wb") as h:
                    for chunk in r.iter_content(1 << 20):
                        h.write(chunk)
            if fmt == "json":
                n = len(json.loads(tmp.read_text()))
            else:
                n = sum(1 for _ in tmp.open()) - 1
            tmp.rename(out)
            print(f"{name}: {n} runs -> {out}", flush=True)
            return
        except Exception as e:
            print(f"{name}: attempt {attempt + 1} failed: {e}", flush=True)
            time.sleep(10 * (attempt + 1))
    raise SystemExit(f"{name}: failed")


if __name__ == "__main__":
    for name in sys.argv[2:] or QUERIES:
        fetch(name)
