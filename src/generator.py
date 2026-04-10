def create_clinical_vcf():
    # Real-world coordinates for EGFR on Genome Build GRCh38
    # 55191822: L858R (The most common mutation)
    # 55181378: T790M (The 'Resistance' mutation)
    # 55174771: S768I (A common clinical variant)
    
    mutations = [
        {"pos": "55191822", "ref": "T", "alt": "G", "id": "L858R"},
        {"pos": "55181378", "ref": "C", "alt": "T", "id": "T790M"},
        {"pos": "55174771", "ref": "G", "alt": "A", "id": "S768I"}
    ]

    filename = "patient_variants.vcf"
    
    with open(filename, "w") as f:
        # Standard VCF Header
        f.write("##fileformat=VCFv4.2\n")
        f.write("##reference=GRCh38\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        
        for m in mutations:
            # Chromosome 7, Position, ID, Ref, Alt
            f.write(f"7\t{m['pos']}\t{m['id']}\t{m['ref']}\t{m['alt']}\t.\t.\t.\n")
            
    print(f"[OK] Created {filename} with {len(mutations)} high-impact clinical variants.")

if __name__ == "__main__":
    create_clinical_vcf()