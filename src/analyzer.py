from Bio.Seq import Seq
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio import Align
import vcfpy


def run_practical_analysis(fasta_path, vcf_path):
    # 1. Load the Healthy Reference from a FASTA file
    # This replaces the hardcoded string!
    record = SeqIO.read(fasta_path, "fasta")
    healthy_dna = record.seq
    
    print(f"Loaded {record.id} from file. Length: {len(healthy_dna)} bp")

    # 2. Open the VCF "Cheat Sheet"
    reader = vcfpy.Reader.from_path(vcf_path)
    
    for mutation in reader:
        # Step D: Virtual Mutagenesis (using file data)
        pos = mutation.POS - 1
        alt_base = mutation.ALT[0].value
        ref_base = mutation.REF
        
        # Inject mutation into the long sequence
        mutated_dna = healthy_dna[:pos] + alt_base + healthy_dna[pos + len(ref_base):]
        
        # Step E: Windowing (The 15-base zoom)
        window_ref = healthy_dna[pos-15 : pos+15]
        window_mut = mutated_dna[pos-15 : pos+15]
        
        # Step F, G, H: Central Dogma Math
        ref_prot = window_ref.translate()
        mut_prot = window_mut.translate()
        
        if ref_prot != mut_prot:
            print(f"MUTATION FOUND at {mutation.POS}: {ref_prot} -> {mut_prot}")
            # This result is what you use for Phase 4 (PubMed Search)
        else:
            print(f"Mutation at {pos} is SYNONYMOUS (DNA changed, but Protein is the same).")
            
# --- THE "DRIVER" CODE (Phase 3 Execution) ---
if __name__ == "__main__":
    run_practical_analysis("EGFR_ref.fasta", "patient_variants.vcf")