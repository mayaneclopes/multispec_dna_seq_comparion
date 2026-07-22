from Bio import SeqIO
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import warnings

warnings.filterwarnings('ignore') #ignoring incomplete codons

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
    comp_seq = seq.complement() #gives cDNA strand
    rev_comp_seq = seq.reverse_complement() #reverse cDNA
    rna_seq = seq.transcribe() #transcribes DNA -> RNA
    protein_seq = seq.translate() #translates DNA/RNA to protein (codons to amnoacids)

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

df = pd.DataFrame(data_list)
#printing rows 
print("=========== STEP 8: DATAFRAME ========= \n")
print(df[["Species", "Length", "GC_Content (%)", "Protein_Length"]])
print("\n" + "="*60 + "\n")
#comparing sequences
longest_seq = df.loc[df["Length"].idxmax()]
shortest_seq = df.loc[df["Length"].idxmin()]
highest_gc = df.loc[df["GC_Content (%)"].idxmax()]
lowest_gc = df.loc[df["GC_Content (%)"].idxmin()]
avg_length = df["Length"].mean()

print("========== STEP 9 - STATISTICS ==========\n")
print(f"• Longest Sequence      : {longest_seq['Species']} ({longest_seq['Length']} bp)")
print(f"• Shortest Sequence     : {shortest_seq['Species']} ({shortest_seq['Length']} bp)")
print(f"• Highest GC Content    : {highest_gc['Species']} ({highest_gc['GC_Content (%)']}%)")
print(f"• Lowest GC Content     : {lowest_gc['Species']} ({lowest_gc['GC_Content (%)']}%)")
print(f"• Average Sequence Length: {avg_length:.2f} bp")

print("========== STEP 10 - VISUALS  ==========\n")

#Bar graph => spec x sequence length
plt.figure(figsize=(8,5)) #def figure size (largura 8', altura 5')
plt.bar(df["Species"], df["Length"], color="skyblue", edgecolor="black") #color of the bars and contour
plt.title("Species x Sequence Length")
plt.xlabel("Species") #label x axis
plt.ylabel("Length (bp)") 
plt.tight_layout() #autom adjust padding of elements s
plt.savefig("species_x_length.png") 
plt.show() #exibition 

#bar graph => spec x gc content
plt.figure(figsize=(8, 5))
plt.bar(df["Species"], df["GC_Content (%)"], color="teal", edgecolor="black")
plt.title("Species x GC Content (%)")
plt.xlabel("Species")
plt.ylabel("GC Content (%)")
plt.tight_layout()
plt.savefig("species_vs_gc_content.png") # Salva a imagem
plt.show()

#pizza graph => average nucleot composition
avg_A = df["Count_A"].mean()
avg_T = df["Count_T"].mean()
avg_G = df["Count_G"].mean()
avg_C = df["Count_C"].mean()

nucleotides = ["A", "T", "G", "C"]
counts = [avg_A, avg_T, avg_G, avg_C]
colors = ["#ff9999", "#66b3ff", "#99ff99", "#ffcc99"]

plt.figure(figsize=(6, 6))
plt.pie(counts, labels=nucleotides, autopct="%1.1f%%", colors=colors, startangle=140)
plt.title("Average Nucleotide Composition")
plt.tight_layout()
plt.savefig("nucleotide_composition.png") # Salva a imagem
plt.show()

#Exporting CSV
df.to_csv("sequence_analysis.csv", index=False)
print("File successfully exported")

print("\n============= DNA ANALYSIS REPORT =============")
print(f"Total Sequences         : {len(df)}")
print(f"Longest Sequence        : {longest_seq['Species']} ({longest_seq['Length']} bp)")
print(f"Shortest Sequence       : {shortest_seq['Species']} ({shortest_seq['Length']} bp)")
print(f"Highest GC Content      : {highest_gc['Species']} ({highest_gc['GC_Content (%)']}%)")
print(f"Lowest GC Content       : {lowest_gc['Species']} ({lowest_gc['GC_Content (%)']}%)")
print(f"Average Sequence Length : {avg_length:.2f} bp")
print("===============================================")