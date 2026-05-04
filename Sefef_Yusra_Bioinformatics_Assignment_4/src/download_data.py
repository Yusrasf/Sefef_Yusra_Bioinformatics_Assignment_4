
import requests
import os

def download_uniprot_fasta(accession, filename):
    url = f"https://rest.uniprot.org/uniprotkb/{accession}.fasta"
    response = requests.get(url)
    if response.status_code == 200:
        with open(filename, 'w') as f:
            f.write(response.text)
        print(f"Downloaded {accession} to {filename}")
    else:
        print(f"Failed to download {accession}")

def download_pfam_fasta(family_id, filename):

    url = f"https://www.ebi.ac.uk/interpro/api/entry/pfam/{family_id}/protein/uniprot?format=fasta"
    response = requests.get(url)
    if response.status_code == 200:
        with open(filename, 'w') as f:
            f.write(response.text)
        print(f"Downloaded Pfam family {family_id} to {filename}")
    else:
        print(f"Failed to download Pfam family {family_id}")

if __name__ == '__main__':
    data_dir = "/home/ubuntu/sequence_alignment_project/data"
    os.makedirs(data_dir, exist_ok=True)


    globins = ["P69905", "P68871", "P02144"]
    for acc in globins:
        download_uniprot_fasta(acc, os.path.join(data_dir, f"{acc}.fasta"))


    proteases = ["P00760", "P00766", "P04189"]
    for acc in proteases:
        download_uniprot_fasta(acc, os.path.join(data_dir, f"{acc}.fasta"))


    synthetic_seq = "ATGC" * 25 # 100 bp
    with open(os.path.join(data_dir, "synthetic_1.fasta"), 'w') as f:
        f.write(">synthetic_1\n" + synthetic_seq + "\n")
    

    synthetic_seq_mut = "ATGC" * 10 + "ATGG" + "ATGC" * 14
    with open(os.path.join(data_dir, "synthetic_2.fasta"), 'w') as f:
        f.write(">synthetic_2\n" + synthetic_seq_mut + "\n")
