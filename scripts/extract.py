#!/usr/bin/env python3
# coding=utf-8

import argparse, sys, re

def main():
    parser = argparse.ArgumentParser(
        description='Extract Helixer GFF features by gene/mRNA ID (ID 来自另一个文件或 GFF)')
    parser.add_argument('-g', '--gff', required=True, help='Helixer GFF')
    parser.add_argument('-l', '--list', required=True,
                        help='ID 文件：纯 ID 列表（每行一个）或 GFF（--gff-mode 时）')
    parser.add_argument('-o', '--out', required=True, help='output GFF')
    parser.add_argument('--gff-mode', action='store_true',
                        help='把 --list 当成 GFF，从第 9 列属性里抓 ID=xxx')
    parser.add_argument('--all', action='store_true',
                        help='keep all children (exon/CDS/UTR/etc); default=CDS only')
    args = parser.parse_args()

    # ---------- 1. 读 ID ----------
    target = set()
    with open(args.list) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            if line == 'Sequence' or line.startswith('Sequence\t') or line.startswith('Sequence '):
                continue
            if args.gff_mode:                       # GFF 模式：到第 9 列抓 ID=
                parts = line.split('\t')
                if len(parts) >= 9:
                    m = re.search(r'ID=([^;]+)', parts[8])
                    if m:
                        target.add(m.group(1))
            else:                                   # 纯文本模式：直接拿第一列
                target.add(line.split()[0])         # 只要第一个字段
    if not target:
        sys.exit('[-] 没有抓到任何 ID，请检查 --list 文件格式或是否加 --gff-mode')

    # ---------- 2. 扫描主 GFF，收集 needed_gene / needed_mrna ----------
    needed_gene = set()
    needed_mrna = set()
    nbslrr_lines = []

    with open(args.gff) as f:
        for line in f:
            if line.startswith('#') or line.strip() == '':
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 9:
                continue
            feat, attr = parts[2], parts[8]

            if feat == 'NBSLRR':
                # NLR-Annotator uses GFF2 NBSLRR records and does not emit
                # gene/mRNA IDs that can be matched to a protein-results TSV.
                # Keep these candidate loci as the original NLR annotation.
                nbslrr_lines.append(line)
            elif feat == 'gene':
                m = re.search(r'ID=([^;]+)', attr)
                if m and m.group(1) in target:
                    needed_gene.add(m.group(1))
            elif feat in ['mRNA','transcript']:
                m_id = re.search(r'ID=([^;]+)', attr)
                m_par = re.search(r'Parent=([^;]+)', attr)
                if m_par and m_par.group(1) in target:
                    if m_id:
                        needed_mrna.add(m_id.group(1))
                if m_id and m_id.group(1) in target:
                    needed_mrna.add(m_id.group(1))
                    if m_par:
                        needed_gene.add(m_par.group(1))
                elif m_par and m_par.group(1) in target:  # 列表里是 geneID
                    if m_id:
                        needed_mrna.add(m_id.group(1))

    # NLR-Annotator GFF2 fallback.
    if not needed_gene and not needed_mrna and nbslrr_lines:
        with open(args.out, 'w') as out:
            out.writelines(nbslrr_lines)
        print(
            f'[done] {args.out}  {len(target)} IDs processed; '
            f'wrote {len(nbslrr_lines)} NBSLRR features'
        )
        return

    # ---------- 3. 第二遍输出 ----------
    with open(args.gff) as f, open(args.out, 'w') as out:
        for line in f:
            if line.startswith('#') or line.strip() == '':
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 9:
                continue
            feat, attr = parts[2], parts[8]

            if feat == 'gene':
                m = re.search(r'ID=([^;]+)', attr)
                if m and m.group(1) in needed_gene:
                    out.write(line)
            elif feat in ['mRNA','transcript']:
                m = re.search(r'ID=([^;]+)', attr)
                if m and m.group(1) in needed_mrna:
                    out.write(line)
            else:  # 子特征
                m = re.search(r'Parent=([^;]+)', attr)
                if m and (args.all or feat == 'CDS'):
                    parents = [parent for parent in m.group(1).split(',') if parent in needed_mrna]
                    if parents:
                        parts[8] = attr[:m.start(1)] + ','.join(parents) + attr[m.end(1):]
                        out.write('\t'.join(parts) + '\n')

    print(f'[done] {args.out}  {len(target)} IDs processed')

if __name__ == '__main__':
    main()
