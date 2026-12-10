"""Group-wise redundancy and library-level support for the six archived soil assemblies."""
import csv
import hashlib
import json
import os
import platform
import re
import shlex
import shutil
import subprocess
import sys
import traceback
from pathlib import Path

KIT = Path(__file__).resolve().parent
GROUPS = ('Bulk', 'Calliandra', 'Eremophila', 'Hesperaloe', 'PageSprings', 'Whipstone')
ALPHABET = 'ACGTRYSWKMBDHVN'
COMPLEMENT = str.maketrans(ALPHABET, 'TGCAYRSWMKVHDBN')


def read_table(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def write_table(path, fields, rows):
    temp = path.with_suffix(path.suffix + '.tmp')
    with temp.open('w', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(fields.split())
        writer.writerows(rows)
    temp.replace(path)


def verify(path, expected):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            digest.update(block)
    if digest.hexdigest() != expected:
        raise ValueError('SHA-256 mismatch for ' + str(path))


def fasta_records(path):
    header, pieces = None, []
    with path.open() as stream:
        for line in stream:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if header is not None:
                    yield header, ''.join(pieces)
                header, pieces = line[1:].strip(), []
            elif header is None:
                raise ValueError('Sequence before FASTA header')
            else:
                pieces.append(line.upper())
    if header is not None:
        yield header, ''.join(pieces)


def exact(group, entry, dest):
    path = Path(entry['fasta'])
    verify(path, entry['sha256'])
    seen, sizes, members = {}, {}, []
    with (dest / 'representatives.fa').open('w') as out:
        for index, (header, seq) in enumerate(fasta_records(path), 1):
            if not header or not seq or set(seq).difference(ALPHABET):
                raise ValueError('Invalid FASTA record at ordinal ' + str(index))
            reverse = seq.translate(COMPLEMENT)[::-1]
            key = min(seq, reverse)
            if key not in seen:
                label = '{}_{:06d}'.format(group, index)
                seen[key] = (label, seq == key)
                sizes[label] = len(seq)
                out.write('>{}\n{}\n'.format(label, seq))
            label, forward_is_key = seen[key]
            strand = '+' if forward_is_key == (seq == key) else '-'
            members.append((group, index, header, label, strand, len(seq)))
    bases = sum(row[-1] for row in members)
    if len(members) != int(entry['records']) or bases != int(entry['bases']) or not sizes:
        raise ValueError('Original FASTA counts disagree with archived assembly metrics')
    write_table(dest / 'exact_membership.tsv', 'group record original_header representative relative_strand length_nt', members)
    write_table(dest / 'exact_summary.tsv', 'group input_records input_nt exact_representatives exact_representative_nt redundant_records',
                [(group, len(members), bases, len(sizes), sum(sizes.values()), len(members) - len(sizes))])
    return sizes


def run_tool(cmd, dest):
    with (dest / 'commands.log').open('a') as log:
        log.write(' '.join(shlex.quote(str(x)) for x in cmd) + '\n')
        log.flush()
        subprocess.run(cmd, cwd=dest, stdout=log, stderr=subprocess.STDOUT, check=True)


def cluster_membership(path, sizes):
    clusters, seen = [], set()
    with path.open() as stream:
        for line in stream:
            if line.startswith('>Cluster '):
                clusters.append([])
            else:
                match = re.search(r'>([^ ]+)\.\.\.', line)
                if not match or not clusters or match[1] not in sizes or match[1] in seen:
                    raise ValueError('Unexpected member in CD-HIT output')
                seen.add(match[1])
                clusters[-1].append((match[1], line.rstrip().endswith('*')))
    if seen != set(sizes):
        raise ValueError('CD-HIT did not account for every exact representative')
    result = []
    for cluster in clusters:
        labels = [name for name, is_rep in cluster if is_rep]
        if len(labels) != 1:
            raise ValueError('Expected one representative per cluster')
        result.extend((name, labels[0]) for name, _ in cluster)
    return result, len(clusters)


def near(group, dest, sizes, threads):
    run_tool(['cd-hit-est', '-i', 'representatives.fa', '-o', 'near.fa', '-c', '0.99', '-G', '0',
              '-aS', '0.95', '-aL', '0.95', '-n', '10', '-r', '1', '-g', '1',
              '-T', str(threads), '-M', '8000', '-d', '0'], dest)
    members, count = cluster_membership(dest / 'near.fa.clstr', sizes)
    write_table(dest / 'near_membership.tsv', 'exact_representative near_representative', members)
    write_table(dest / 'near_summary.tsv', 'group exact_representatives near_clusters', [(group, len(sizes), count)])


def coverage(lines, sizes):
    observed = {key: [0, 0] for key in sizes}
    previous = {}
    for line in lines:
        label, position, depth = line.rstrip().split('\t')
        pos, value = int(position), int(depth)
        if label not in sizes or not previous.get(label, 0) < pos <= sizes[label] or value < 0:
            raise ValueError('Invalid or duplicate depth coordinate')
        previous[label] = pos
        observed[label][0] += value > 0
        observed[label][1] += value
    return observed


def map_library(group, library, dest, sizes, threads):
    name = library['library']
    for mate in ['r1', 'r2']:
        verify(Path(library[mate + '_path']), library[mate + '_sha256'])
    bam = dest / (name + '.bam')
    commands = [
        ['bowtie2', '--end-to-end', '--sensitive', '--seed', '0', '-p', str(max(1, threads - 2)),
         '-x', 'index', '-1', library['r1_path'], '-2', library['r2_path']],
        ['samtools', 'view', '-u', '-q', '20', '-F', '3844', '-'],
        ['samtools', 'sort', '-m', '1G', '-o', str(bam), '-']]
    pipeline = ' | '.join(' '.join(shlex.quote(x) for x in cmd) for cmd in commands)
    run_tool(['bash', '-o', 'pipefail', '-c', pipeline], dest)
    run_tool(['samtools', 'quickcheck', str(bam)], dest)
    cmd = ['samtools', 'depth', '-s', '-q', '0', '-Q', '20', str(bam)]
    with (dest / 'commands.log').open('a') as log:
        log.write(' '.join(cmd) + '\n')
        log.flush()
        with subprocess.Popen(cmd, cwd=dest, stdout=subprocess.PIPE, stderr=log, universal_newlines=True) as proc:
            with proc.stdout as stream:
                stats = coverage(stream, sizes)
            if proc.wait():
                raise RuntimeError('samtools depth failed')
    rows = []
    for label, length in sizes.items():
        covered, total_depth = stats[label]
        rows.append((group, name, library['retained_pairs'], label, length, covered, total_depth,
                     '{:.6f}'.format(100 * covered / length), '{:.6f}'.format(total_depth / length)))
    write_table(dest / (name + '_coverage.tsv'), 'group library input_pairs exact_representative length_nt covered_nt sum_depth breadth_pct mean_depth', rows)
    bam.unlink()


def main():
    if len(sys.argv) != 4:
        raise SystemExit("Usage: catalog.py GROUP OUTPUT_ROOT INPUT_ROOT")
    group, root, inputs = sys.argv[1], Path(sys.argv[2]).resolve(), Path(sys.argv[3]).resolve()
    required = ('cd-hit-est', 'samtools', 'bowtie2-build', 'bowtie2')
    missing = [name for name in required if not shutil.which(name)]
    if missing:
        raise SystemExit("Missing executable(s): " + ", ".join(missing))
    root.mkdir(exist_ok=True, parents=True)
    if group not in GROUPS:
        raise ValueError('Unknown environmental group')
    dest = root / group
    dest.mkdir(exist_ok=False)
    status = {'group': group, 'python': platform.python_version(), 'exact': 'pending',
              'near': 'pending', 'mapping': 'pending', 'libraries': {}, 'errors': {}, 'tools': {}}
    def save():
        temp = dest / 'status.tmp'
        temp.write_text(json.dumps(status, indent=2) + '\n')
        temp.replace(dest / 'status.json')
    def attempt(name, action):
        try:
            result = action()
        except Exception as exc:
            status['errors'][name] = str(exc)
            traceback.print_exc()
            return False, None
        return True, result
    save()
    for name, flag in [('bowtie2','--version'), ('bowtie2-build','--version'), ('samtools','--version'), ('cd-hit-est','-h')]:
        exe = shutil.which(name)
        if exe:
            p = subprocess.run([exe, flag], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            status['tools'][name] = {'path': exe, 'version_output': p.stdout.decode('utf-8', 'replace')[:2000]}
    threads = max(1, int(os.environ.get('SLURM_CPUS_PER_TASK', '8')))
    assemblies = read_table(KIT / 'assemblies.tsv')
    entries = {r['group']: r for r in assemblies}
    if len(assemblies) != 6 or set(entries) != set(GROUPS):
        raise ValueError('Expected six environmental input assemblies')
    entry = entries[group]
    entry['fasta'] = str(inputs / entry['fasta'])
    ok, sizes = attempt('exact', lambda: exact(group, entry, dest))
    status['exact'] = 'complete' if ok else 'failed'
    save()
    if not ok:
        return 1
    ok, _ = attempt('near', lambda: near(group, dest, sizes, threads))
    status['near'] = 'complete' if ok else 'failed'
    save()
    libraries = [r for r in read_table(KIT / 'libraries.tsv') if r['group']==group]
    for lib in libraries:
        for mate in ('r1_path', 'r2_path'):
            lib[mate] = str(inputs / lib[mate])
    required = ['bowtie2-build','bowtie2','samtools']
    if all(shutil.which(n) for n in required):
        built, _ = attempt('index', lambda: run_tool(['bowtie2-build','representatives.fa','index'], dest))
        if built:
            for lib in libraries:
                label = lib['library']
                ok, _ = attempt(label, lambda: map_library(group, lib, dest, sizes, threads))
                status['libraries'][label] = 'complete' if ok else 'failed'
                save()
    else:
        status['errors']['mapping'] = 'Missing tools: ' + ', '.join(n for n in required if not shutil.which(n))
    status['mapping'] = 'complete' if libraries and all(status['libraries'].get(r['library'])=='complete' for r in libraries) else 'incomplete'
    save()
    return int(any(status[k] != 'complete' for k in ('exact','near','mapping')))


if __name__ == '__main__':
    sys.exit(main())
