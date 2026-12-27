"""Python implementations of the required Cython and sequence helpers."""
import re
from types import SimpleNamespace

# Translations of the two .pyx functions in cuteHap 1.0.4, including its coordinate conventions.
def pre_mal(read, insertions, deletions, signals, start, minlen, query):
    for op, length in read.cigartuples:
        if op != 2:
            query += length
        if length >= minlen and op in (1, 2):
            if op == 2:
                deletions.append([start, length])
                signals.append([start, length, 'DEL'])
                start += length
            else:
                insertions.append([start, length, str(read.query_sequence[query-length:query])])
                signals.append([start, length, 'INS'])
        elif op in (0, 2, 3, 7, 8):
            start += length


def improve_overlap_cover(svs, reads, out):
    for i, r in enumerate(reads):
        out.append([r[0], 1, i, r[2], r[3]])
        out.append([r[1], 2, i, r[2], r[3]])
    for i, r in enumerate(svs):
        out.append([r[0], 3, i])
        out.append([r[1], 0, i])


class Cigar:
    def __init__(self, cigar):
        if not re.fullmatch(r'(?:[0-9]+[MIDNSHP=XB])+', cigar):
            raise ValueError('Bad supplementary CIGAR')
        self.cigar = cigar

    def items(self):
        return ((int(n), op) for n, op in re.findall(r'([0-9]+)([MIDNSHP=XB])',self.cigar))


class Seq(str):
    def reverse_complement(self):
        a, b = 'ACGTURYMKSWBDHVN', 'TGCAAYRKMSWVHDBN'
        return self.translate(str.maketrans(a+a.lower(),b+b.lower()))[::-1]


cigar = SimpleNamespace(Cigar=Cigar)
