# UniProt Gene
Python script that takes a list of gene IDs from an Excel file (modify the script according to the input file type) and automatically fetches their protein descriptions from the UniProt API.

# Description
Manually looking up protein descriptions for hundreds of genes is time-consuming. \
This script automates that process by querying the UniProt Knowledge Base (UniProtKB) for each gene ID in your input file, extracting the top protein name hit, and compiling everything into a clean annotated Excel file. \
It is designed for use with any UniProt detectable gene IDs.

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
import pandas as pd
import requests
import time

# 🔹 INPUT FILE
input_file = "/path to/list_genes.xlsx"   # your Excel file
column_name = "Gene"         # column with gene IDs

# 🔹 OUTPUT FILE
output_file = "/path to/list_description.xlsx"

# Read Excel
df = pd.read_excel(input_file)

# Store results
descriptions = []

for gene in df[column_name]:
    try:
        url = "https://rest.uniprot.org/uniprotkb/search"
        
        params = {
            "query": str(gene),
            "fields": "protein_name",
            "format": "tsv",
            "size": 1   # 👈 IMPORTANT: only first hit (modify this accordingly)
        }

        response = requests.get(url, params=params)
        
        if response.status_code == 200 and len(response.text.split("\n")) > 1:
            lines = response.text.strip().split("\n")
            if len(lines) > 1:
                first_hit = lines[1].split("\t")[0]
                descriptions.append(first_hit)
            else:
                descriptions.append("No result")
        else:
            descriptions.append("No result")

        # avoid rate limit
        time.sleep(0.5)

    except Exception as e:
        descriptions.append("Error")

# Add to dataframe
df["Description"] = descriptions

# Save output
df.to_excel(output_file, index=False)

print("✅ Annotation complete! Saved to:", output_file)
```
