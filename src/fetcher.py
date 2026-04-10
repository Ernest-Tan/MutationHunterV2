import os
from Bio import Entrez, SeqIO

# --- Configuration ---
# Always identify yourself to NCBI when using their API
Entrez.email = "ernesttyx@example.com" 
Entrez.tool = "MutationAnalysisPipeline"

def fetch_reference_sequence(gene_symbol, organism="Homo sapiens"):
    """
    Automates the supply chain: Searches for a gene, finds the 
    RefSeq (Reference Sequence), and downloads the FASTA data.
    """
    print(f"Initializing sequence for: {gene_symbol} ({organism})")
    
    try:
        # 1. Search for the gene to get the internal ID
        search_query = f"{gene_symbol}[Gene Name] AND {organism}[Organism] AND RefSeq[Filter]"
        with Entrez.esearch(db="nucleotide", term=search_query, retmax=1) as handle:
            search_results = Entrez.read(handle)
            
        if not search_results['IdList']:
            raise ValueError(f"No sequences found for {gene_symbol}. Check the symbol.")

        gene_id = search_results['IdList'][0]
        print(f"[+] Found ID: {gene_id}. Downloading FASTA...")

        # 2. Fetch the actual sequence data (FASTA format)
        with Entrez.efetch(db="nucleotide", id=gene_id, rettype="fasta", retmode="text") as handle:
            record = SeqIO.read(handle, "fasta")

        # 3. Save to local storage for Phase 2
        filename = f"{gene_symbol}_ref.fasta"
        SeqIO.write(record, filename, "fasta")
        
        print(f"[OK] {gene_symbol} reference saved to {filename}")
        return filename

    except Exception as e:
        print(f"[!] Data acquisition failed: {e}")
        return None

if __name__ == "__main__":
    # Example usage: Fetching the 'Healthy' EGFR sequence
    fetch_reference_sequence("EGFR")