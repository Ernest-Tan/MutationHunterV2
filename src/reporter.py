import vcfpy
from Bio.Seq import Seq
from Bio.Data import IUPACData

class MutationReporter:
    def __init__(self):
        # Hydropathy scale (Kyte-Doolittle)
        self.hydropathy = {
            'A': 1.8, 'R': -4.5, 'N': -3.5, 'D': -3.5, 'C': 2.5,
            'Q': -3.5, 'E': -3.5, 'G': -0.4, 'H': -3.2, 'I': 4.5,
            'L': 3.8, 'K': -3.9, 'M': 1.9, 'F': 2.8, 'P': -1.6,
            'S': -0.8, 'T': -0.7, 'W': -0.9, 'Y': -1.3, 'V': 4.2
        }
        
        # Charge at physiological pH (approx 7.4)
        self.charges = {
            'R': 1, 'K': 1, 'H': 0.1,  # Positive
            'D': -1, 'E': -1,          # Negative
            'A': 0, 'N': 0, 'C': 0, 'Q': 0, 'G': 0, 'I': 0, 'L': 0, 
            'M': 0, 'F': 0, 'P': 0, 'S': 0, 'T': 0, 'W': 0, 'Y': 0, 'V': 0
        }

    def analyze_biochemical_impact(self, wild_aa, mut_aa):
        """Calculates the 'Chemical Delta' between two residues."""
        delta_hydro = self.hydropathy.get(mut_aa, 0) - self.hydropathy.get(wild_aa, 0)
        delta_charge = self.charges.get(mut_aa, 0) - self.charges.get(wild_aa, 0)
        
        return {
            "hydropathy_change": round(delta_hydro, 2),
            "charge_change": round(delta_charge, 2),
            "severity": "HIGH" if abs(delta_hydro) > 3 or abs(delta_charge) >= 1 else "MODERATE"
        }

    def generate_report(self, mutation_id, wild_seq, mut_seq):
        """
        mutation_id: e.g., 'L858R'
        wild_seq: Original amino acid window
        mut_seq: Mutated amino acid window
        """
        # Extract the specific AA change from the ID (L858R -> L and R)
        ref_aa = mutation_id[0]
        alt_aa = mutation_id[-1]
        
        impact = self.analyze_biochemical_impact(ref_aa, alt_aa)
        
        print(f"--- Clinical Impact Report: EGFR {mutation_id} ---")
        print(f"Mutation: {ref_aa} (Wild-type) -> {alt_aa} (Variant)")
        print(f"Hydropathy Delta: {impact['hydropathy_change']}")
        print(f"Charge Delta: {impact['charge_change']}")
        
        # Logic for the "Professor-level" explanation
        explanation = self._interpret_delta(ref_aa, alt_aa, impact)
        print(f"Clinical Context: {explanation}")
        print("-" * 40)

    def _interpret_delta(self, ref, alt, impact):
        if impact['charge_change'] > 0:
            return f"Introduction of a positive charge ({alt}) may disrupt salt bridges or attract ATP phosphates."
        elif impact['hydropathy_change'] > 2:
            return f"Significant increase in hydrophobicity may cause protein misfolding or buried core instability."
        elif impact['hydropathy_change'] < -2:
            return f"Loss of hydrophobic residue ({ref}) likely destabilizes the transmembrane domain or hydrophobic pocket."
        return "Substitution results in subtle physicochemical changes."

# Example Usage:
if __name__ == "__main__":
    reporter = MutationReporter()
    # Scenario: L858R (Leucine to Arginine)
    reporter.generate_report("L858R", "VITQLMPFG", "VITQRMPFG")