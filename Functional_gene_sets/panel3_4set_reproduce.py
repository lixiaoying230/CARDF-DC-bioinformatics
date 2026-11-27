#!/usr/bin/env python3
"""
Figure 1, Panel 3: curated gene-set expression-change heatmap.

Reproduces the four-gene-set paired change-score heatmaps directly from the
source gene-expression XLSX. Uses Python's standard-library XLSX XML reader to
avoid importing a very large workbook into memory with a spreadsheet package.

Not GSEA/GSVA, enrichment analysis, or a receptor activation assay.

Examples:
    python panel3_4set_reproduce.py --xlsx DGE_20261106_12260747_2_0_none.xlsx --outdir panel3_reproduced
    python panel3_4set_reproduce.py --input-csv panel3_4set_FPKM_input.csv --outdir panel3_reproduced

Required: Python 3.13.5, NumPy 2.3.5, Matplotlib 3.10.8
Also uses only standard-library csv, zipfile, xml.etree and argparse.
"""
from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile
from xml.etree.ElementTree import iterparse

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Curated descriptive lists, not a validated pathway-enrichment database.
GENE_SETS = {
    'CLR-related\ngene set': [
        'CLEC4E','CLEC7A','FCER1G','IL1B','TNF','IL6','IL12B','IL23A','PTGS2','JUN'
    ],
    'Costimulation/activation\ngene set': [
        'CD80','CD86','CD83','CD40','CCR7','TNFSF4','TNFSF9','ICAM1'
    ],
    'NF-κB/inflammatory\ngene set': [
        'NFKB1','NFKB2','NFKBIA','TNFAIP3','TRAF1','TRAF5','BIRC3',
        'TNF','IL1B','CXCL1','CXCL2','CXCL3','CXCL8','PTGS2'
    ],
    'Cytokine/chemokine\ngene set': [
        'TNF','IL1A','IL1B','IL6','IL12A','IL12B','IL18','IL23A',
        'CCL2','CCL4','CCL5','CXCL8','CXCL9','CXCL10','CXCL11','CCR7'
    ],
}
COMPARISONS = (('Dec','UT'),('Fc','UT'),('DF','UT'),('LPS','UT'),('CAR','MK'))
REPLICATES = (1, 2, 3)
NS = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
SAMPLE_COLUMNS = [f'{group}_{rep}_fpkm'
                  for rep in REPLICATES
                  for group in ('LPS','Dec','Fc','DF','MK','CAR','UT')]


def col_index(cell_ref: str) -> int:
    n = 0
    for ch in cell_ref:
        if not ch.isalpha():
            break
        n = n * 26 + ord(ch.upper()) - ord('A') + 1
    return n - 1


def get_shared_strings(z: ZipFile) -> list[str]:
    """OOXML shared-string table (handles rich-text shared strings)."""
    strings = []
    with z.open('xl/sharedStrings.xml') as fh:
        for _, node in iterparse(fh, events=('end',)):
            if node.tag == NS + 'si':
                strings.append(''.join((text.text or '') for text in node.iter(NS + 't')))
                node.clear()
    return strings


def read_fpkm_from_xlsx(path: Path) -> tuple[dict[str, np.ndarray], dict[str, int]]:
    """Extract only target genes / 21 FPKM columns; average duplicate symbols.

    A duplicated gene symbol (different gene_id) is averaged within each sample,
    matching the processing used for the first version of this heatmap.
    """
    targets = {g for genes in GENE_SETS.values() for g in genes}
    grouped: dict[str, list[list[float]]] = defaultdict(list)
    header = None
    with ZipFile(path) as z:
        shared = get_shared_strings(z)
        with z.open('xl/worksheets/sheet1.xml') as fh:
            for _, row in iterparse(fh, events=('end',)):
                if row.tag != NS + 'row':
                    continue
                values = {}
                for cell in row:
                    if cell.tag != NS + 'c':
                        continue
                    pos = col_index(cell.attrib['r'])
                    raw = cell.findtext(NS + 'v')
                    if raw is None:
                        val = None
                    elif cell.attrib.get('t') == 's':
                        val = shared[int(raw)]
                    elif cell.attrib.get('t') in ('str', 'inlineStr'):
                        val = raw
                    else:
                        val = raw
                    values[pos] = val
                row_num = int(row.attrib['r'])
                if row_num == 1:
                    header = {str(value): col for col, value in values.items() if value is not None}
                    required = {'gene_name', *SAMPLE_COLUMNS}
                    missing_cols = required - set(header)
                    if missing_cols:
                        raise ValueError(f'Missing required source columns: {sorted(missing_cols)}')
                    gn_idx = header['gene_name']
                    sample_indices = [header[c] for c in SAMPLE_COLUMNS]
                elif header is not None:
                    gene = values.get(gn_idx)
                    if gene in targets:
                        vector = []
                        for ix in sample_indices:
                            val = values.get(ix)
                            vector.append(float(val) if val not in ('', None, 'NA', 'NaN') else np.nan)
                        grouped[gene].append(vector)
                row.clear()
    missing_genes = sorted(targets - set(grouped))
    if missing_genes:
        raise ValueError(f'Curated genes absent from source: {missing_genes}')
    data = {gene: np.nanmean(np.asarray(vectors, dtype=float), axis=0)
            for gene, vectors in grouped.items()}
    for gene, arr in data.items():
        if not np.isfinite(arr).all() or (arr < 0).any():
            raise ValueError(f'Invalid or missing expression for {gene}.')
    return data, {gene: len(vectors) for gene, vectors in grouped.items()}


def read_aggregated_fpkm_csv(path: Path) -> tuple[dict[str, np.ndarray], dict[str, int]]:
    """Read the included 38-gene x 21-sample expression matrix."""
    data = {}
    with path.open('r', encoding='utf-8-sig', newline='') as fh:
        reader = csv.DictReader(fh)
        missing_columns = {'gene_name', *SAMPLE_COLUMNS} - set(reader.fieldnames or ())
        if missing_columns:
            raise ValueError(f'Input CSV missing columns: {sorted(missing_columns)}')
        for row in reader:
            gene = row['gene_name']
            if gene in data:
                raise ValueError(f'Duplicate gene symbol in aggregated input CSV: {gene}')
            data[gene] = np.asarray([float(row[col]) for col in SAMPLE_COLUMNS], dtype=float)
    expected = {g for genes in GENE_SETS.values() for g in genes}
    if expected - set(data):
        raise ValueError(f'Missing genes in input CSV: {sorted(expected - set(data))}')
    for gene, vec in data.items():
        if not np.isfinite(vec).all() or (vec < 0).any():
            raise ValueError(f'Non-finite or negative FPKM values in input CSV for {gene}')
    return data, {gene: 1 for gene in data}


def write_csv(path: Path, header: list[str], rows):
    with path.open('w', newline='', encoding='utf-8-sig') as fh:
        writer = csv.writer(fh)
        writer.writerow(header)
        writer.writerows(rows)


def render_heatmap(matrix: np.ndarray, outdir: Path, numbers: bool, limit: float):
    fig, ax = plt.subplots(figsize=(5.9, 3.6))
    im = ax.imshow(matrix, cmap='RdBu_r', vmin=-limit, vmax=limit,
                   aspect='auto', interpolation='nearest')
    ax.set_xticks(range(len(COMPARISONS)))
    ax.set_xticklabels([g for g, _ in COMPARISONS], fontsize=10)
    ax.set_yticks(range(len(GENE_SETS)))
    ax.set_yticklabels(list(GENE_SETS), fontsize=10)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_xticks(np.arange(-.5, matrix.shape[1], 1), minor=True)
    ax.set_yticks(np.arange(-.5, matrix.shape[0], 1), minor=True)
    ax.grid(which='minor', color='white', linestyle='-', linewidth=1.5)
    ax.tick_params(which='minor', bottom=False, left=False)
    if numbers:
        for i in range(matrix.shape[0]):
            for j in range(matrix.shape[1]):
                val = float(matrix[i, j])
                fg = 'white' if abs(val) > limit * .45 else 'black'
                ax.text(j, i, f'{val:.2f}', ha='center', va='center',
                        fontsize=8.6, color=fg)
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label('Mean paired Δlog2(FPKM+1)', fontsize=9.5)
    cbar.ax.tick_params(labelsize=8.5)
    plt.tight_layout()
    suffix = 'numbers' if numbers else 'nonumbers'
    fig.savefig(outdir / f'panel3_4set_heatmap_{suffix}.png', dpi=300)
    fig.savefig(outdir / f'panel3_4set_heatmap_{suffix}.pdf')
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description='Reproduce Panel 3: curated four-gene-set heatmap.')
    sources = p.add_mutually_exclusive_group(required=True)
    sources.add_argument('--xlsx', type=Path, help='Original 21-sample XLSX.')
    sources.add_argument('--input-csv', type=Path, help='Included 38-gene aggregated FPKM CSV.')
    p.add_argument('--outdir', type=Path, default=Path('.'))
    args = p.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    if args.xlsx is not None:
        expression, duplicate_counts = read_fpkm_from_xlsx(args.xlsx)
    else:
        expression, duplicate_counts = read_aggregated_fpkm_csv(args.input_csv)
    col_idx = {s: i for i, s in enumerate(SAMPLE_COLUMNS)}

    ordered_unique_genes = list(dict.fromkeys(g for gs in GENE_SETS.values() for g in gs))
    write_csv(args.outdir / 'panel3_4set_FPKM_input.csv', ['gene_name', *SAMPLE_COLUMNS],
              [[g, *expression[g].tolist()] for g in ordered_unique_genes])
    write_csv(args.outdir / 'panel3_4set_gene_sets.csv', ['gene_set', 'gene_symbol'],
              [[name.replace('\n',' '), g] for name, genes in GENE_SETS.items() for g in genes])
    write_csv(args.outdir / 'panel3_4set_source_mapping.csv', ['gene_symbol','number_of_source_rows'],
              [[g, duplicate_counts[g]] for g in ordered_unique_genes])

    long_rows = []
    summary_rows = []
    matrix = np.zeros((len(GENE_SETS), len(COMPARISONS)), dtype=float)
    for i, (name, genes) in enumerate(GENE_SETS.items()):
        for j, (treatment, control) in enumerate(COMPARISONS):
            deltas = []
            for rep in REPLICATES:
                t_idx = col_idx[f'{treatment}_{rep}_fpkm']
                c_idx = col_idx[f'{control}_{rep}_fpkm']
                # Equal gene weights. Paired within the same experimental round.
                per_gene_delta = [np.log2(expression[g][t_idx] + 1) -
                                  np.log2(expression[g][c_idx] + 1)
                                  for g in genes]
                score = float(np.mean(per_gene_delta))
                deltas.append(score)
                long_rows.append([name, treatment, rep, score])
            avg = float(np.mean(deltas))
            sd = float(np.std(deltas, ddof=1))
            matrix[i,j] = avg
            summary_rows.append([name, treatment, avg, sd, len(REPLICATES), len(genes)])

    write_csv(args.outdir / 'panel3_4set_long.csv',
              ['module','treatment','round','delta_logexpr'], long_rows)
    write_csv(args.outdir / 'panel3_4set_summary.csv',
              ['module','treatment','mean','std','n_experiments','n_genes'], summary_rows)
    write_csv(args.outdir / 'panel3_4set_matrix.csv',
              ['module', *(g for g,_ in COMPARISONS)],
              [[name, *matrix[i].tolist()] for i,name in enumerate(GENE_SETS)])

    color_limit = float(np.max(np.abs(matrix)))
    render_heatmap(matrix,args.outdir, numbers=True, limit=color_limit)
    render_heatmap(matrix,args.outdir, numbers=False, limit=color_limit)
    print('Completed: 4 gene sets x 5 comparisons; 3 paired independent rounds.')
    print('Total unique genes:',len(ordered_unique_genes))
    print('Source rows per gene (1 means unique):',duplicate_counts)
    print('Symmetric color limit: ±',color_limit)
    print('Heatmap matrix:')
    for name,values in zip(GENE_SETS,matrix):
        print(name.replace('\n',' '), ' '.join(f'{x:.6f}' for x in values))


if __name__ == '__main__':
    main()
