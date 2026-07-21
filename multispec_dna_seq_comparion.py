from Bio import SeqIO
import pandas as pd

fasta_file = "sequences.fasta"

data_list = [] #empy list will hold dics with results for each species

for record in SeqIO.parse(fasta_file, "fasta"):
    seq = record.seq
    seq_len = len(seq)

    count_A = seq.count("A")
    count_T = seq.count("T")
    count_G = seq.count("G")
    count_C = seq.count("C")

    gc_content = ((count_G + count_C) / seq_len) * 100 #GC Content formula in%

    #Biopython operations:
    comp_seq = seq.complement()
    rev_comp_seq = seq.reverse_complement()
    rna_seq = seq.transcribe()
    protein_seq = seq.translate()

    species_data = { #storing all data into a dictionary
        "Species": record.id,
        "Description": record.description,
        "Length": seq_len,
        "Count_A": count_A,
        "Count_T": count_T,
        "Count_G": count_G,
        "Count_C": count_C,
        "GC_Content (%)": round(gc_content, 2),
        "Protein_Length": len(protein_seq),
        "RNA_Sequence": str(rna_seq),
        "Protein_Sequence": str(protein_seq)
    }

    data_list.append(species_data) #adding dic of this species into the list
#initial test
print(f"Processing concluded for {len(data_list)} species\n")
print("Ex:")
print(data_list[0])
