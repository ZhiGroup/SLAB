#!/usr/bin/env python3
"""
match_maps.py — interpolate a DeCODE genetic map (Halldorsson et al. 2019,
Science, file aau1043_datas3.gz) to the site positions of a VCF.

Input DeCODE format (one interval per row, GRCh38):
  # comment lines starting with '#'
  Chr  Begin  End  cMperMb  cM
  chr1  1431813  1515567  0.032...  0.00271775...
  ...
`cM` is the cumulative centiMorgan position at the END of the interval.

The VCF positions must be in the same build as the DeCODE map; lift over the
map beforehand if the VCF is on a different build.

Usage:
  python3 match_maps.py <vcf(.gz)> <decode_map(.gz)> <chrom> > out.map

Example:
  python3 match_maps.py chr2.smooth.vcf.gz aau1043_datas3.gz chr2 > chr2.map

Output (tab-separated, one row per VCF site on <chrom>):
  <bp_position>\t<cM>
"""
import sys
import bisect
import gzip


def _open(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path, 'r')


def read_vcf_positions(path, chrom):
    """Yield POS for each VCF record matching <chrom>."""
    want = chrom
    want_alt = chrom[3:] if chrom.startswith('chr') else 'chr' + chrom
    with _open(path) as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.split('\t', 3)
            if len(parts) < 2:
                continue
            c = parts[0]
            if c == want or c == want_alt:
                try:
                    yield int(parts[1])
                except ValueError:
                    continue


def read_decode_map(path, chrom):
    """
    Read the DeCODE Science map for one chromosome.
    Returns two parallel lists: end_pos (int) and cM (float), sorted by position.
    """
    want = chrom if chrom.startswith('chr') else 'chr' + chrom
    end_pos, cm = [], []
    with _open(path) as f:
        for line in f:
            if line.startswith('#') or line.startswith('Chr'):
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 5:
                continue
            if parts[0] != want:
                continue
            try:
                end_pos.append(int(parts[2]))
                cm.append(float(parts[4]))
            except ValueError:
                continue
    return end_pos, cm


def main():
    if len(sys.argv) != 4:
        print("Usage: python3 match_maps.py <vcf(.gz)> <decode_map(.gz)> <chrom>",
              file=sys.stderr)
        sys.exit(1)

    vcf, mapfile, chrom = sys.argv[1], sys.argv[2], sys.argv[3]

    end_pos, cm = read_decode_map(mapfile, chrom)
    if not end_pos:
        print(f"ERROR: no rows for {chrom} in {mapfile}", file=sys.stderr)
        sys.exit(1)

    for pos in read_vcf_positions(vcf, chrom):
        i = bisect.bisect_left(end_pos, pos)
        if i == 0:
            v = cm[0]
        elif i >= len(end_pos):
            v = cm[-1]
        else:
            p1, p2 = end_pos[i - 1], end_pos[i]
            c1, c2 = cm[i - 1], cm[i]
            v = c1 if p1 == p2 else c1 + (c2 - c1) * (pos - p1) / (p2 - p1)
        print(f"{pos}\t{v:.6f}")


if __name__ == "__main__":
    main()
