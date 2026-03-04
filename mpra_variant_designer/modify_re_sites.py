#!/bin/env python
"""
    modify_re_sites.py: modify mpra test sequences by mutating existing RE sites

    Copyright (C) 2025 Dongwon Lee

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program.  If not, see <http://www.gnu.org/licenses/>.
"""

import sys
import logging
import argparse

def main(argv = sys.argv):
    desc_txt = "refine the mpra construct sequence data by scanning and mutating restriction enzyme sites"

    parser = argparse.ArgumentParser(description=desc_txt, formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser.add_argument("mpra_construct_file", help="mpra construct file. It is an output of extract_mpra_elements.py")
    parser.add_argument("-r", "--resite1", default="CCTGCAGG", help="set the 1st re site")
    parser.add_argument("-n", "--nt1", default="A", help="nucleotide used to destory the 1st re site at pos1 position")
    parser.add_argument("-p", "--pos1", type=int, default=1, help="position of the 1st re site to be mutated (1-based)")
    parser.add_argument("-R", "--resite2", default="GAATTC", help="set the 2nd re site")
    parser.add_argument("-N", "--nt2", default="T", help="nucleotide used to destory the 2nd re site at pos2 position")
    parser.add_argument("-P", "--pos2", type=int, default=1, help="position of the 2st re site to be mutated (1-based)")
    parser.add_argument("-l", "--left-flanking", default="CAACT", help="left-flanking sequence")
    parser.add_argument("-f", "--right-flanking", default="CCTGC", help="right-flanking sequence")
    parser.add_argument("-o", "--output", default='mpra_elements_modified_output.txt', help="output file name")
    parser.add_argument("-x", "--remove-re-elements", action="store_true",
                        help="remove elements containing RE sites instead of modifying them")
    parser.add_argument("-v", "--verbose", action="store_true",
                        help="enable verbose (INFO-level) logging")

    args = parser.parse_args(argv[1:])

    log_level = logging.INFO if args.verbose else logging.WARNING
    logging.basicConfig(level=log_level, format='%(levelname)s: %(message)s', stream=sys.stderr)

    vids = []
    vid2data = dict()
    fp = open(args.mpra_construct_file, 'rt')
    for line in fp:
        (construct_id, seq) = line.strip().split('\t')

        # construct id example: chr1_180979994_rs4495657_T_C_ref
        [chrom, pos, rsid, ref, alt, alleletype] = construct_id.split('_')
        vid = ':'.join([chrom, pos, rsid, ref, alt])
        if vid not in vid2data:
            vid2data[vid] = dict()
            vids.append(vid)

        seq_c = args.left_flanking + seq + args.right_flanking
        re1_positions = [(i,1) for i in range(len(seq_c)) if seq_c.startswith(args.resite1, i)]
        re2_positions = [(i,2) for i in range(len(seq_c)) if seq_c.startswith(args.resite2, i)]
        re_positions = re1_positions + re2_positions

        if re_positions:
            logging.info('%s %s: found %d RE site(s)', vid, alleletype, len(re_positions))
            for (p, t) in re_positions:
                re_name = args.resite1 if t == 1 else args.resite2
                context = seq_c[p:p + len(re_name)]
                logging.info('  RE%d (%s) at seq_c pos %d: %s', t, re_name, p, context)
        else:
            logging.info('%s %s: no RE sites found', vid, alleletype)

        vid2data[vid][alleletype] = ([construct_id, seq], re_positions)

    fp.close()

    fout = open(args.output, 'w')
    for vid in vids:
        if 'ref' not in vid2data[vid] or 'alt' not in vid2data[vid]:
            logging.warning('%s: missing ref or alt allele, skipping', vid)
            continue

        ref_re_set = set(vid2data[vid]['ref'][1])
        alt_re_set = set(vid2data[vid]['alt'][1])

        if args.remove_re_elements:
            if ref_re_set or alt_re_set:
                logging.warning('%s: excluded (remove mode, RE sites present in ref=%s alt=%s)',
                                vid, ref_re_set, alt_re_set)
                continue
        else:
            # Exclude pairs where RE site positions differ between ref and alt
            if ref_re_set != alt_re_set:
                logging.warning('%s: excluded (RE site positions differ; ref=%s, alt=%s)',
                                vid, ref_re_set, alt_re_set)
                continue

        for atype in ('ref', 'alt'):
            (data, positions) = vid2data[vid][atype]
            for (p, t) in positions:
                if t == 1:
                    pos_re = args.pos1 - 1
                    nt = args.nt1
                else:
                    pos_re = args.pos2 - 1
                    nt = args.nt2

                seq = data[1]
                start_offset = len(args.left_flanking)
                seq_pos = p + pos_re - start_offset

                if seq_pos < 0 or seq_pos >= len(seq):
                    logging.warning('%s %s: RE%d at seq_c pos %d, mutation pos %d out of bounds '
                                    '(seq len %d), skipping site',
                                    vid, atype, t, p, seq_pos, len(seq))
                    continue

                orig_nt = seq[seq_pos]
                if orig_nt == nt:
                    logging.warning('%s %s: RE%d at seq_c pos %d, seq pos %d already has %s',
                                    vid, atype, t, p, seq_pos, nt)

                logging.info('%s %s: RE%d at seq_c pos %d, mutating seq pos %d: %s -> %s',
                             vid, atype, t, p, seq_pos, orig_nt, nt)
                data[1] = seq[0:seq_pos] + nt + seq[(seq_pos + 1):]

            fout.write("%s\t%s\n" % (data[0], data[1]))

    fout.close()

if __name__ == "__main__":
    main()
