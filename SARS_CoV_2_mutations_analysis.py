#The aim of this script is to take in the NCBI SARS-CoV-2 mutations CSV and the NC_045512.2 SARS-CoV-2 genome
#It then takes each mutation's coordinates and counts the Gs in the 50nt window around it (-25/+25), ranks each window and finds the top 10 G-enriched regions

#IMPORTS
from Bio import SeqIO #reads FASTA file
import csv #for mutations csv
import sys

window = 50
threshold = 16
top_n = 10
Pos_col = 3

#1 Read the FASTA file
def read_fasta (file):
    for fasta in SeqIO.parse(file, "fasta"):
        return fasta.id, str(fasta.seq).upper()

#2 Reading the mutation coordinates
def read_mutations(file):
    mutations = []
    with open(file) as f:
        for row in csv.reader(f):
            if len(row) <= Pos_col or not row[Pos_col].isdigit():
                continue
            mutations.append((row[0], row[1], int(row[Pos_col])))
    return mutations

#3 Counting the Gs around each mutation
def gs_in_window(sequence, pos, window_size=window):
    half = window_size // 2
    start = pos - half
    end = start + window_size -1
    if start < 1 or end > len(sequence):
        return None  #in case the window is outside our wanted genome
    sub = sequence[start - 1:end]
    return start, end, sub.count("G")

#4 Main function

def main():
    fasta_file = sys.argv[1] if len(sys.argv) > 1 else "NC_045512.2.fasta"
    mutations_file = sys.argv[2] if len(sys.argv) > 2 else "mutations.csv"
    outfile = "mutations_flanking_G.tsv"

    name, genome = read_fasta(fasta_file)
    mutations = read_mutations(mutations_file)

    results = []
    seen = set()
    for gene, aa, pos in mutations:
        w = gs_in_window(genome, pos)
        if w is None:
            continue
        start, end, g = w
        if (start, end) in seen:  # same window from a repeated position
            continue
        seen.add((start, end))
        results.append((gene, aa, pos, start, end, g))

    results.sort(key=lambda r: r[5], reverse=True) #Reverse the order so highest G content is first

    #making the output file
    with open (outfile, "w") as f:
        f.write("Name\tGene\tMutation\tPosition\tStart\tEnd\tG-content\tAbove_threshold\n")
        for gene, aa, pos, start, end, g in results:
            f.write(f"{name}\t{gene}\t{aa}\t{pos}\t{start}\t{end}\t{g}\t{'yes' if g >= threshold else 'no'}\n")

if __name__ == "__main__":
    main()
