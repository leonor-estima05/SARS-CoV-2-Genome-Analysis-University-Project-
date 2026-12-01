#This script is for taking in FASTA files (NC_045512.2), calculate G content by 50nt windows (and sliding 1 nt) and storing the results which have over 16 Gs (according to threshold from script 2) as a tab-deliminated text file
#This keeps windows which have higher than or equal to 16 (threshold)

#IMPORTS

from Bio import SeqIO #for reading the shuffled FASTA file)
import numpy as np
import sys

window = 50
step = 1
threshold = 16


#1 TAKING IN FASTA FILE WITH SeqIO

def read_fasta(file):
    ans = {}
    for fasta in SeqIO.parse(file, "fasta"):
        ans[fasta.id]=str(fasta.seq).upper() # so it doesnt crash
    return ans


#2 COUNTING Gs and SLIDING

def count_gs(sequence, window_size = window, step = step):

    count_g = np.frombuffer(sequence.encode(), dtype=np.uint8) == ord("G") #this counts the G in the given window
    running = np.concatenate(([0], np.cumsum(count_g))) #this makes the count cummulative instead of constant recounting
    counts = running[window_size:] - running[:-window_size]
    return counts[::step]

#this will return an array with number of Gs in the window starting at i+1 so its moving by 1nt

#3 FILTERING BY CUTOFF

def filter_window(name, counts, threshold=threshold, window_size=window, step=step):
    hits =[]
    for i, g in enumerate(counts):
        if g >= threshold:
            start = i * step +1
            end = start + window_size -1 #to give the start and end bases of the window for the table
            hits.append((name, start, end, int(g)))
    return hits

#4 MAKING OUTPUT FILE

def output_file(hits, outfile = "significant_windows_viacutoff.tsv"):
    with open(outfile, "w") as f:
        f.write("Name\tStart\tEnd\tG-content\n")
        for name, start, end, g in hits:
            f.write(f"{name}\t{start}\t{end}\t{g}\n")

#5 MAIN FUNCTION

def main():
    infile = sys.argv[1] if len(sys.argv) > 1 else "NC_045512.2.fasta"
    outfile = "significant_windows_viacutoff.tsv"

    sequences = read_fasta(infile)

    all_hits = []
    for name, seq in sequences.items():
        counts = count_gs(seq)
        all_hits.extend(filter_window(name, counts))

    output_file(all_hits, outfile)

if __name__ == "__main__":
    main()
