#!/usr/bin/env python
"""Write a final [AS_Event].MATS.[JC|JCEC].txt file.

Does the work of paste.py, inclusion_level.py, FDR.py, and joinFiles.py in one
process. The output is the same as from running those scripts, but only the
p-values and the event definitions are kept in memory.
"""

from __future__ import print_function

import argparse


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stats', required=True,
                        help='the read counts of each event followed by either'
                        ' PValue, or PValue and FDR')
    parser.add_argument('--from-gtf', required=True,
                        help='the event definitions')
    parser.add_argument('--out', required=True, help='the file to write')
    parser.add_argument('--add-fdr', action='store_true',
                        help='calculate the FDR from the PValue column')
    return parser.parse_args()


def calculate_fdr(p_values):
    """Benjamini-Hochberg adjusted p-values"""
    num_values = len(p_values)
    descending = sorted(range(num_values), key=p_values.__getitem__,
                        reverse=True)
    fdr = [None] * num_values
    current_min = 1
    for i, p_index in enumerate(descending):
        value = p_values[p_index] * num_values / (num_values - i)
        # On a tie use the float so that it is written as 1.0
        if value <= current_min:
            current_min = value

        fdr[p_index] = current_min

    return fdr


def read_p_values(stats_path):
    with open(stats_path, 'rt') as stats_handle:
        stats_handle.readline()  # skip header
        return [float(line.rstrip('\n').rsplit('\t', 1)[1])
                for line in stats_handle]


def read_events(from_gtf_path):
    events_by_id = dict()
    with open(from_gtf_path, 'rt') as from_gtf_handle:
        header = from_gtf_handle.readline().strip()
        for line in from_gtf_handle:
            line = line.strip()
            events_by_id.setdefault(line.split('\t', 1)[0], line)

    return header, events_by_id


def split_counts(counts_str):
    if counts_str == '':
        return list()

    return map(float, counts_str.split(','))


def inclusion_levels(inc_str, skip_str, inc_len, skip_len):
    """Returns the comma separated levels, and their mean if there is one"""
    strings = list()
    total = 0
    num_defined = 0
    for inc, skip in zip(split_counts(inc_str), split_counts(skip_str)):
        if inc + skip == 0:
            strings.append('NA')
            continue

        level = round(inc / inc_len / (inc / inc_len + skip / skip_len), 3)
        strings.append(str(level))
        total += level
        num_defined += 1

    mean = total / num_defined if num_defined else None
    return ','.join(strings), mean


def make_table(stats_path, from_gtf_path, out_path, add_fdr):
    fdr = calculate_fdr(read_p_values(stats_path)) if add_fdr else None
    events_header, events_by_id = read_events(from_gtf_path)
    with open(stats_path, 'rt') as stats_handle, open(out_path, 'wt') as out:
        header_columns = [events_header, stats_handle.readline().rstrip('\n')]
        if add_fdr:
            header_columns.append('FDR')

        header_columns.extend(['IncLevel1', 'IncLevel2', 'IncLevelDifference'])
        out.write('\t'.join(header_columns) + '\n')

        for i, line in enumerate(stats_handle):
            line = line.rstrip('\n')
            (event_id, inc_1, skip_1, inc_2, skip_2, inc_len,
             skip_len) = line.split('\t', 7)[:7]
            event = events_by_id.get(event_id)
            if event is None:
                continue

            inc_len = int(inc_len)
            skip_len = int(skip_len)
            levels_1, mean_1 = inclusion_levels(inc_1, skip_1, inc_len,
                                                skip_len)
            levels_2, mean_2 = inclusion_levels(inc_2, skip_2, inc_len,
                                                skip_len)
            difference = 'NA'
            if mean_1 is not None and mean_2 is not None:
                difference = str(round(mean_1 - mean_2, 3))

            columns = [event, line]
            if add_fdr:
                columns.append(str(fdr[i]))

            columns.extend([levels_1, levels_2, difference])
            out.write('\t'.join(columns) + '\n')


def main():
    args = parse_args()
    make_table(args.stats, args.from_gtf, args.out, args.add_fdr)


if __name__ == '__main__':
    main()
