# UniProt Gene
Python script that takes a list of gene IDs from an Excel file (modify the script according to the input file type) and automatically fetches their protein descriptions from the UniProt API integrated with NCBI blast.

# Description
Manually looking up protein descriptions for hundreds of genes is time-consuming. \
This script automates that process by querying the UniProt Knowledge Base (UniProtKB) for each gene ID in your input file, extracting the top protein name hit, and compiling everything into a clean annotated Excel file. \
It is designed for use with any UniProt detectable gene IDs. \
In case the gene desscription is Uncharacterized, it extracts the protein sequences and performs blastp.

# Requirements
Python version: 
Python 3.7 or higher \
Install all dependencies: \
```python
bashpip install pandas requests openpyxl
```

# Pipeline
Input Excel (gene IDs) > 
For each gene ID: GET https://rest.uniprot.org/uniprotkb/search, ?query=<gene_id>, &fields=protein_name, &format=tsv, &size=1 > 
Parse first hit from TSV response and Sleep 0.5s  (rate limit buffer) > 
Append Description column > 
Save as output Excel

*Note - The script processes one gene at a time with a 0.5-second delay between each. For a list of 1000 genes, expect a runtime of approximately 8–10 minutes. This is expected behaviour and not a bug.

# python script for the workflow
```python
"""
Annotate a list of genes via UniProt, and for any gene whose description
comes back as "Uncharacterized", fetch its protein sequence and run it
through NCBI BLAST (blastp vs nr) to suggest probable identities.

Requirements:
    pip install pandas requests biopython openpyxl

IMPORTANT — read before running on a large gene list:
NCBI's web BLAST service (used here via Biopython's NCBIWWW.qblast) is not
designed for high-volume scripted queries. NCBI's usage policy asks for no
more than one search every ~10 seconds, and each search can take anywhere
from 1 to 10+ minutes depending on server load. If your "Uncharacterized"
list is more than ~10-20 genes, this script will be slow and NCBI may
throttle or temporarily block your IP. For larger-scale work, the standard
approach is local BLAST+ (blastp) against a local/mirrored nr or swissprot
database, which is much faster and has no rate limits.
"""

import time
import pandas as pd
import requests
from Bio.Blast import NCBIWWW, NCBIXML

# ---------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------
input_file = "/path to/list_genes.xlsx"        # your Excel file
column_name = "Gene"                            # column with gene IDs
output_file = "/path to/list_description.xlsx"  # output file

BLAST_HITS_TO_REPORT = 3     # how many top BLAST hits to keep per query
BLAST_PROGRAM = "blastp"     # protein BLAST
BLAST_DATABASE = "nr"        # NCBI non-redundant protein DB
BLAST_EXPECT = 10            # e-value threshold
UNIPROT_SLEEP = 0.5          # be polite to UniProt's API
NCBI_SLEEP = 3               # conservative pause between BLAST submissions


# ---------------------------------------------------------------
# STEP 1: Query UniProt for protein name + accession
# ---------------------------------------------------------------
def query_uniprot(gene_id):
    """Return (accession, protein_name) for the top UniProt hit."""
    url = "https://rest.uniprot.org/uniprotkb/search"
    params = {
        "query": str(gene_id),
        "fields": "accession,protein_name",  # accession explicitly requested
        "format": "tsv",
        "size": 1,
    }
    try:
        response = requests.get(url, params=params, timeout=30)
        if response.status_code != 200:
            return None, "No result"
        lines = response.text.strip().split("\n")
        if len(lines) < 2:
            return None, "No result"
        cols = lines[1].split("\t")
        accession = cols[0] if len(cols) > 0 else None
        protein_name = cols[1] if len(cols) > 1 else "No result"
        return accession, protein_name
    except Exception as e:
        return None, f"Error: {e}"


# ---------------------------------------------------------------
# STEP 2: Fetch protein FASTA sequence for a UniProt accession
# ---------------------------------------------------------------
def fetch_uniprot_fasta(accession):
    url = f"https://rest.uniprot.org/uniprotkb/{accession}.fasta"
    try:
        r = requests.get(url, timeout=30)
        if r.status_code == 200 and r.text.startswith(">"):
            return r.text
    except Exception:
        pass
    return None


# ---------------------------------------------------------------
# STEP 3: Run NCBI BLAST (blastp vs nr) and return top hits
# ---------------------------------------------------------------
def run_ncbi_blast(fasta_seq, gene_id):
    try:
        result_handle = NCBIWWW.qblast(
            BLAST_PROGRAM,
            BLAST_DATABASE,
            fasta_seq,
            expect=BLAST_EXPECT,
            hitlist_size=BLAST_HITS_TO_REPORT,
        )
        blast_record = NCBIXML.read(result_handle)
        result_handle.close()

        hits = []
        for alignment in blast_record.alignments[:BLAST_HITS_TO_REPORT]:
            hsp = alignment.hsps[0]
            pct_identity = 100 * hsp.identities / hsp.align_length
            hits.append(
                {
                    "hit_id": alignment.hit_id,
                    "title": alignment.title,
                    "evalue": hsp.expect,
                    "pct_identity": round(pct_identity, 1),
                }
            )
        return hits
    except Exception as e:
        print(f"  BLAST failed for {gene_id}: {e}")
        return []


# ---------------------------------------------------------------
# MAIN
# ---------------------------------------------------------------
def main():
    df = pd.read_excel(input_file)

    accessions = []
    descriptions = []

    print("Step 1/2: Querying UniProt for gene descriptions...")
    for gene in df[column_name]:
        acc, desc = query_uniprot(gene)
        accessions.append(acc)
        descriptions.append(desc)
        time.sleep(UNIPROT_SLEEP)

    df["Accession"] = accessions
    df["Description"] = descriptions

    print("Step 2/2: Running NCBI BLAST for uncharacterized genes...")

    hit_cols = [[] for _ in range(BLAST_HITS_TO_REPORT)]
    evalue_cols = [[] for _ in range(BLAST_HITS_TO_REPORT)]
    identity_cols = [[] for _ in range(BLAST_HITS_TO_REPORT)]

    for _, row in df.iterrows():
        desc = str(row["Description"]).strip().lower()
        acc = row["Accession"]
        gene_id = row[column_name]

        is_uncharacterized = "uncharacterized" in desc
        hits = []

        if is_uncharacterized and acc:
            print(f"  BLASTing {gene_id} ({acc})...")
            fasta_seq = fetch_uniprot_fasta(acc)
            if fasta_seq:
                hits = run_ncbi_blast(fasta_seq, gene_id)
            time.sleep(NCBI_SLEEP)

        for i in range(BLAST_HITS_TO_REPORT):
            if i < len(hits):
                hit_cols[i].append(hits[i]["title"])
                evalue_cols[i].append(hits[i]["evalue"])
                identity_cols[i].append(hits[i]["pct_identity"])
            else:
                hit_cols[i].append("")
                evalue_cols[i].append("")
                identity_cols[i].append("")

    for i in range(BLAST_HITS_TO_REPORT):
        df[f"BLAST_Hit_{i+1}"] = hit_cols[i]
        df[f"BLAST_Hit_{i+1}_Evalue"] = evalue_cols[i]
        df[f"BLAST_Hit_{i+1}_PctIdentity"] = identity_cols[i]

    df.to_excel(output_file, index=False)
    print("✅ Annotation + BLAST complete! Saved to:", output_file)


if __name__ == "__main__":
    main()
```
