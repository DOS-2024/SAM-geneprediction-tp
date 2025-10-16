import argparse
import sys
import os
import csv
import re
import textwrap
from re import Pattern
from pathlib import Path
from typing import List, Union, Optional


def isfile(path: str) -> Path:  # pragma: no cover
    """Check if path is an existing file.

    :param path: (str) Path to the file

    :raises ArgumentTypeError: If file does not exist

    :return: (Path) Path object of the input file
    """
    myfile = Path(path)
    if not myfile.is_file():
        if myfile.is_dir():
            msg = f"{myfile.name} is a directory."
        else:
            msg = f"{myfile.name} does not exist."
        raise argparse.ArgumentTypeError(msg)
    return myfile


def get_arguments(): # pragma: no cover
    """Retrieves the arguments of the program.

    :return: An object that contains the arguments
    """
    # Parsing arguments
    parser = argparse.ArgumentParser(description=__doc__, usage=
                                     "{0} -h"
                                     .format(sys.argv[0]))
    parser.add_argument('-i', dest='genome_file', type=isfile, required=True, 
                        help="Complete genome file in fasta format")
    parser.add_argument('-g', dest='min_gene_len', type=int, 
                        default=50, help="Minimum gene length to consider (default 50).")
    parser.add_argument('-s', dest='max_shine_dalgarno_distance', type=int, 
                        default=16, help="Maximum distance from start codon "
                        "where to look for a Shine-Dalgarno motif (default 16).")
    parser.add_argument('-d', dest='min_gap', type=int, default=40,
                        help="Minimum gap between two genes - shine box not included (default 40).")
    parser.add_argument('-p', dest='predicted_genes_file', type=Path, 
                        default=Path("predict_genes.csv"),
                        help="Tabular file giving position of predicted genes")
    parser.add_argument('-o', dest='fasta_file', type=Path,
                        default=Path("genes.fna"),
                        help="Fasta file giving sequence of predicted genes")
    return parser.parse_args()


def read_fasta(fasta_file: Path) -> str:
    """Extract genome sequence from fasta files.

    :param fasta_file: (Path) Path to the fasta file.
    :return: (str) Sequence from the genome. 
    """
    sequence_lines = []
    with fasta_file.open("r") as f:
        for line in f:
            if line.startswith(">"):
                continue
            sequence_lines.append(line.strip())
    return "".join(sequence_lines).upper()


def find_start(start_regex: Pattern, sequence: str, start: int, stop: int) -> Union[int, None]:
    """Find next start codon before an end position.

    :param start_regex: A regex object that identifies a start codon.
    :param sequence: (str) Sequence from the genome
    :param start: (int) Start position of the research
    :param stop: (int) Stop position of the research
    :return: (int) If exist, position of the start codon. Otherwise None. 
    """
    start_index = max(0, start)  # pas -1 ici
    stop_index = len(sequence) if stop is None else stop
    match = start_regex.search(sequence, start_index, stop_index)
    if match:
        return match.start()  # retourne en 0-based, attendu par le test
    return None


def find_stop(stop_regex: Pattern, sequence: str, start: int) -> Union[int, None]:
    """Find next stop codon that should be in the same reading phase as the start.

    :param stop_regex: A regex object that identifies a stop codon.
    :param sequence: (str) Sequence from the genome
    :param start: (int) Start position of the research
    :return: (int) If exist, position of the stop codon. Otherwise None. 
    """
    start_index = start
    for match in stop_regex.finditer(sequence, start_index):
        if (match.start() - start_index) % 3 == 0:
            return match.start()
    return None



def has_shine_dalgarno(shine_regex: Pattern, sequence: str, start: int, max_shine_dalgarno_distance: int) -> bool:
    """Find a shine dalgarno motif before the start codon

    :param shine_regex: A regex object that identifies a shine-dalgarno motif.
    :param sequence: (str) Sequence from the genome
    :param start: (int) Position of the start in the genome
    :param max_shine_dalgarno_distance: (int) Maximum distance of the shine dalgarno to the start position
    :return: (boolean) true -> has a shine dalgarno upstream to the gene, false -> no
    """
    search_start = start - max_shine_dalgarno_distance
    search_end = start - 6
    if search_start < 0 or search_end <= search_start:
        return False
    match = shine_regex.search(sequence, search_start, search_end)
    return match is not None

def predict_genes(sequence: str, start_regex: Pattern, stop_regex: Pattern, shine_regex: Pattern, 
                  min_gene_len: int, max_shine_dalgarno_distance: int, min_gap: int) -> List:
    probable_genes = []
    seq_len = len(sequence)
    current_pos = 0  # ⚠️ ici aussi mettre 0 pour être cohérent avec find_start en 0-based

    while (seq_len - current_pos) >= min_gap:
        start_codon_pos = find_start(start_regex, sequence, current_pos, None)
        if start_codon_pos is None:
            break

        stop_codon_pos = find_stop(stop_regex, sequence, start_codon_pos)
        if stop_codon_pos is None:
            current_pos = start_codon_pos + 1
            continue

        gene_length = (stop_codon_pos - start_codon_pos) + 3
        if gene_length >= min_gene_len:
            if has_shine_dalgarno(shine_regex, sequence, start_codon_pos, max_shine_dalgarno_distance):
                probable_genes.append([start_codon_pos + 1, stop_codon_pos + 3])  # +1 et +3 ici car on veut 1-based pour le résultat
                current_pos = stop_codon_pos + 3 + min_gap
            else:
                current_pos = start_codon_pos + 1
        else:
            current_pos = start_codon_pos + 1

    return probable_genes   # ✅ indispensable


# ========================
# Fonctions utilitaires
# ========================

def fill(sequence: str, width: int = 60) -> str:
    """Wrap fasta sequence in lines of fixed width."""
    return os.linesep.join(textwrap.wrap(sequence, width))


def write_genes_pos(predicted_genes_file: Path, probable_genes: List[List[int]]) -> None:
    """Write list of gene positions.

    :param predicted_genes_file: (Path) Output file of gene positions.
    :param probable_genes: List of [start, stop] position of each predicted genes.
    """
    try:
        with predicted_genes_file.open("wt") as predict_genes:
            predict_genes_writer = csv.writer(predict_genes, delimiter=",")
            predict_genes_writer.writerow(["Start", "Stop"])
            predict_genes_writer.writerows(probable_genes)
    except IOError:
        sys.exit(f"Error cannot open {predicted_genes_file}")


def write_genes(fasta_file: Path, sequence: str, probable_genes: List[List[int]], sequence_rc: str,
                probable_genes_comp: List[List[int]]):
    """Write gene sequence in fasta format

    :param fasta_file: (Path) Output fasta file.
    :param sequence: (str) Sequence of genome file in 5'->3'.
    :param probable_genes: (list) List of [start, stop] position of each predicted genes in 5'->3'.
    :param sequence_rc: (str) Sequence of genome file in 3' -> 5'.
    :param probable_genes_comp: (list)List of [start, stop] position of each predicted genes in 3' -> 5'.
    """
    try:
        with open(fasta_file, "wt") as fasta:
            for i, gene_pos in enumerate(probable_genes):
                fasta.write(">gene_{0}{1}{2}{1}".format(
                    i + 1, os.linesep,
                    fill(sequence[gene_pos[0] - 1:gene_pos[1]])))
            i = i + 1
            for j, gene_pos in enumerate(probable_genes_comp):
                fasta.write(">gene_{0}{1}{2}{1}".format(
                    i + 1 + j, os.linesep,
                    fill(sequence_rc[gene_pos[0] - 1:gene_pos[1]])))
    except IOError:
        sys.exit(f"Error cannot open {fasta_file}")


def reverse_complement(sequence: str) -> str:
    """Get the reverse complement

    :param sequence: (str) DNA Sequence.
    :return: (str) Reverse complemented sequence.
    """
    complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
    return ''.join([complement[base] for base in sequence[::-1]])


# ========================
# Main
# ========================

def main() -> None:  # pragma: no cover
    """
    Main program function
    """
    # Regex definitions
    start_regex = re.compile('AT[TG]|[ATCG]TG')       # start codons
    stop_regex = re.compile('TA[GA]|TGA')             # stop codons
    shine_regex = re.compile('A?G?GAGG|GGAG|GG.{1}GG')  # Shine-Dalgarno motif

    # Récupération des arguments
    args = get_arguments()

    # Lecture de la séquence
    sequence = read_fasta(args.genome_file)
    seq_len = len(sequence)

    # Recherche de gènes sens +
    probable_genes = predict_genes(
        sequence, start_regex, stop_regex, shine_regex,
        args.min_gene_len, args.max_shine_dalgarno_distance, args.min_gap
    )

    # Recherche de gènes sens -
    sequence_rc = reverse_complement(sequence)
    probable_genes_comp = predict_genes(
        sequence_rc, start_regex, stop_regex, shine_regex,
        args.min_gene_len, args.max_shine_dalgarno_distance, args.min_gap
    )

    # ✅ Conversion des coordonnées du brin complémentaire vers le brin direct
    probable_genes_comp_converted = []
    for start, stop in probable_genes_comp:
        new_start = seq_len - stop + 1
        new_stop = seq_len - start + 1
        probable_genes_comp_converted.append([new_start, new_stop])

    # Écriture des résultats
    write_genes_pos(args.predicted_genes_file, probable_genes + probable_genes_comp_converted)
    write_genes(args.fasta_file, sequence, probable_genes, sequence_rc, probable_genes_comp)

if __name__ == '__main__':
    main()