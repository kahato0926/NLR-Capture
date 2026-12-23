#!/usr/bin/env python3
# extract_A_merge_B.py
import re, argparse, csv, os

def main():
    ap = argparse.ArgumentParser(
        description='从 results_A.tsv 提取 GFF 中 Liftoff/mRNA 的 ID 对应行，再与 results_B.tsv 合并成 final_results.tsv')
    ap.add_argument('-g', '--gff', required=True, help='输入 GFF')
    ap.add_argument('-a', '--tsv_a', required=True, help='待提取的 results_A.tsv')
    ap.add_argument('-b', '--tsv_b', required=True, help='被合并的 results_B.tsv')
    ap.add_argument('-o', '--out', default='final_results.tsv', help='输出文件（默认 final_results.tsv）')
    args = ap.parse_args()

    # 1. 收集 GFF 里的 ID
    ids = set()
    id_re = re.compile(r'(?:^|;)ID=([^;]+)')
    with open(args.gff) as gff:
        for line in gff:
            if line.startswith('#'):
                continue
            cols = line.rstrip('\n').split('\t')
            if len(cols) >= 9 and cols[1] == 'Liftoff' and cols[2] == 'mRNA':
                m = id_re.search(cols[8])
                if m:
                    ids.add(m.group(1))
    print(f'从 GFF 提取到 {len(ids)} 个 Liftoff mRNA ID')

    # 2. 读 A 并过滤
    with open(args.tsv_a, newline='') as f:
        r = csv.reader(f, delimiter='\t')
        header = next(r, None)
        a_rows = {tuple(row) for row in r if row and row[0] in ids}

    # 3. 读 B
    with open(args.tsv_b, newline='') as f:
        r = csv.reader(f, delimiter='\t')
        h2 = next(r, None)
        b_rows = {tuple(row) for row in r if row}
        if header is None:
            header = h2

    # 4. 合并并写回
    merged = sorted(a_rows | b_rows)
    with open(args.out, 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        if header:
            w.writerow(header)
        w.writerows(merged)
    print(f'合并完成，总行数：{len(merged)}')

if __name__ == '__main__':
    main()
