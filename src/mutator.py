import vcfpy
from Bio import SeqIO
from Bio.Seq import Seq

def apply_mutations(ref_fasta, vcf_file):
    # Load the reference genome
    record = SeqIO.read(ref_fasta, "fasta")
    
    # Convert Seq to a list of characters for easy editing
    sequence_list = list(str(record.seq))
    
    reader = vcfpy.Reader.from_path(vcf_file)
    
    for vcf_rec in reader:
        # VCF is 1-based, Python is 0-based
        pos = vcf_rec.POS - 1
        ref_allele = vcf_rec.REF
        alt_allele = vcf_rec.ALT[0].value
        
        # Validation Check: Match the length of the reference allele
        actual_ref = "".join(sequence_list[pos : pos + len(ref_allele)])
        
        if actual_ref != ref_allele:
            print(f"[!] Warning: Mismatch at {vcf_rec.POS}. VCF expects {ref_allele}, but FASTA has {actual_ref}")
            continue

        # The "Digital Surgery":
        # 1. Clear the space where the reference allele was
        for i in range(len(ref_allele)):
            sequence_list[pos + i] = ""
        
        # 2. Insert the alternative allele at the start position
        sequence_list[pos] = alt_allele
        
        print(f"Applied: {ref_allele} -> {alt_allele} at position {vcf_rec.POS}")

    # Join the list back into a single string and create a new Seq object
    record.seq = Seq("".join(sequence_list))
    
    # Save the 'Virtual Patient' sequence
    output_name = "patient_egfr_mutated.fasta"
    SeqIO.write(record, output_name, "fasta")
    print(f"\nSuccess! Virtual Patient sequence saved to {output_name}")

if __name__ == "__main__":
    try:
        apply_mutations("./data/variants/EGFR_ref.fasta", "patient_variants.vcf")
    except Exception as e:
        print(f"An error occurred: {e}")