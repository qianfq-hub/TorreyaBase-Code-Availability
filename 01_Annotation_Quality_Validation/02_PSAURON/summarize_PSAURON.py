#!/usr/bin/env python3
"""Summarize four PSAURON CSV outputs and reproduce the two Figure 2c tests.
Requires Python 3 and NumPy. No embedded data or plotting dependencies.
"""
import argparse
import csv
from math import erfc, sqrt
from pathlib import Path
import numpy as np

ORDER = ('NC', 'NCC', 'TGA_V5.1', 'TGA_V5.1_longest')


def read_scores(path):
    """Find the CSV header after the PSAURON metadata and validate every row."""
    required = {'description', 'psauron_is_protein', 'in_frame_score',
                'mean_out_of_frame_score'}
    inframe, outframe, positive = [], [], []
    with path.open(encoding='utf-8-sig', newline='') as handle:
        for line in handle:
            header = next(csv.reader([line]))
            if required.issubset(header):
                break
        else:
            raise ValueError(f'PSAURON header not found: {path}')
        for row in csv.DictReader(handle, fieldnames=header):
            if not row.get('description') or None in row:
                raise ValueError(f'Malformed record: {path}')
            a = float(row['in_frame_score'])
            b = float(row['mean_out_of_frame_score'])
            status = row['psauron_is_protein'].strip().lower()
            if not (0 <= a <= 1 and 0 <= b <= 1) or status not in ('true', 'false'):
                raise ValueError(f'Invalid score/classification: {path}, {row["description"]}')
            inframe.append(a)
            outframe.append(b)
            positive.append(status == 'true')
    if not inframe:
        raise ValueError(f'No CDS records: {path}')
    return np.asarray(inframe), np.asarray(outframe), np.asarray(positive)


def summarize(name, a, b, positive):
    n = len(a)
    return dict(Dataset=name, CDS_sequences=n,
                Positive_n=int(positive.sum()), Positive_pct=100*positive.mean(),
                Mean=float(a.mean()), Median=float(np.median(a)),
                Q1=float(np.quantile(a, .25)), Q3=float(np.quantile(a, .75)),
                Inframe_ge_0_5=int(np.sum(a >= .5)),
                Inframe_le_0_5_n=int(np.sum(a <= .5)),
                Inframe_le_0_5_pct=100*np.mean(a <= .5),
                Inframe_eq_0_5_n=int(np.sum(a == .5)),
                Mean_out_of_frame_ge_0_5_n=int(np.sum(b >= .5)),
                Mean_out_of_frame_ge_0_5_pct=100*np.mean(b >= .5))


def mann_whitney_asymptotic(x, y):
    """Two-sided Mann-Whitney U with tie and continuity corrections."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    sy = np.sort(y)
    less = np.searchsorted(sy, x, side='left')
    less_or_equal = np.searchsorted(sy, x, side='right')
    u = float(np.sum(less + (less_or_equal - less) / 2.0))
    n1, n2 = len(x), len(y)
    n = n1 + n2
    _, tie_counts = np.unique(np.concatenate((x, y)), return_counts=True)
    correction = float(np.sum(tie_counts.astype(np.float64)**3 - tie_counts)) / (n*(n-1))
    variance = n1*n2 / 12.0 * ((n+1) - correction)
    if variance <= 0:
        # All scores tied: no rank difference.
        p_two_sided = 1.0
    else:
        z = max(0.0, abs(u - n1*n2/2.0) - 0.5) / sqrt(variance)
        p_two_sided = erfc(z / sqrt(2.0))
    rank_biserial = 2.0*u/(n1*n2) - 1.0
    return u, p_two_sided, rank_biserial


def pairwise_stats(data):
    """Original two prespecified contrasts and Holm correction."""
    tests = []
    for comparator in ('NC', 'NCC'):
        x, y = data['TGA_V5.1_longest'], data[comparator]
        u, p, r = mann_whitney_asymptotic(x, y)
        tests.append(dict(Group1='TGA_V5.1_longest_CDS', Group2=comparator,
                          n1=len(x), n2=len(y), Mann_Whitney_U=u,
                          P_two_sided=p, Rank_biserial=r,
                          Median_difference=float(np.median(x)-np.median(y))))
    order = sorted(range(2), key=lambda i: tests[i]['P_two_sided'])
    previous = 0.0
    for k, i in enumerate(order):
        previous = max(previous, min(1.0, (2-k)*tests[i]['P_two_sided']))
        tests[i]['P_Holm'] = previous
    return tests


def write_tsv(path, rows):
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True, help='Directory containing four PSAURON CSV files')
    parser.add_argument('--output', type=Path, required=True, help='Directory for summary TSV files')
    args = parser.parse_args()
    data, summaries = {}, []
    for name in ORDER:
        a, b, positive = read_scores(args.input / f'{name}_psauron.csv')
        data[name] = a
        summaries.append(summarize(name, a, b, positive))
    tests = pairwise_stats(data)
    args.output.mkdir(parents=True, exist_ok=True)
    write_tsv(args.output / 'PSAURON_summary.tsv', summaries)
    write_tsv(args.output / 'Fig2c_MannWhitney_Holm_v3.tsv', tests)
    for row in summaries:
        print(f"{row['Dataset']}: n={row['CDS_sequences']}, positive={row['Positive_pct']:.2f}%, median={row['Median']:.5f}, in-frame <=0.5={row['Inframe_le_0_5_pct']:.2f}%, mean out-of-frame >=0.5={row['Mean_out_of_frame_ge_0_5_pct']:.2f}%")
    for row in tests:
        print(f"{row['Group1']} vs {row['Group2']}: U={row['Mann_Whitney_U']}, Holm P={row['P_Holm']:.6e}, r_rb={row['Rank_biserial']:+.6f}")


if __name__ == '__main__':
    main()
