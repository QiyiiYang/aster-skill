"""Disk-backed export lookups and streaming TSV writers for many proteomes."""
from contextlib import contextmanager
import csv
import json
import sqlite3

from Bio import SeqIO
from workflow_io import PipelineError


@contextmanager
def tsv_writer(path, fields):
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        yield writer


class DiskStore:
    def __init__(self, path, prepared, samples):
        self.db = sqlite3.connect(path)
        self.db.execute('PRAGMA cache_size=-8192')
        self.db.execute('CREATE TABLE reps (id TEXT PRIMARY KEY, sample TEXT, data TEXT)')
        self.db.execute('CREATE TABLE seqs (kind TEXT, id TEXT, seq TEXT, PRIMARY KEY(kind,id))')
        self.db.execute('CREATE TABLE seen (scope TEXT, kind TEXT, id TEXT, PRIMARY KEY(scope,kind,id))')
        self.db.execute('CREATE TABLE loci (branch TEXT, name TEXT, copies INTEGER, taxa INTEGER)')
        try:
            with (prepared / 'representatives.tsv').open(encoding='utf-8', newline='') as handle:
                for row in csv.DictReader(handle, delimiter='\t'):
                    self.db.execute('INSERT INTO reps VALUES (?,?,?)', (row['id'], row['sample'], json.dumps(row)))
            for kind, directory in [('protein', 'proteomes'), ('cds', 'cds')]:
                for sample in samples:
                    with (prepared / directory / (sample + '.fa')).open() as handle:
                        for record in SeqIO.parse(handle, 'fasta'):
                            if self.rep(record.id)['sample'] != sample:
                                raise PipelineError('Prepared FASTA sample mismatch')
                            self.db.execute('INSERT INTO seqs VALUES (?,?,?)', (kind, record.id, str(record.seq)))
            n = self.db.execute('SELECT COUNT(*) FROM reps').fetchone()[0]
            if self.db.execute('SELECT COUNT(*) FROM seqs').fetchone()[0] != n * 2:
                raise PipelineError('Incomplete prepared protein/CDS set')
            self.db.commit()
        except BaseException:
            self.close()
            raise

    def rep(self, identifier):
        row = self.db.execute('SELECT data FROM reps WHERE id=?', (identifier,)).fetchone()
        if not row:
            raise PipelineError(f'Unknown or mismatched native gene ID: {identifier}')
        return json.loads(row[0])

    def sequence(self, kind, identifier):
        row = self.db.execute('SELECT seq FROM seqs WHERE kind=? AND id=?', (kind, identifier)).fetchone()
        if not row:
            raise PipelineError(f'Missing prepared sequence: {identifier}')
        return row[0]

    def mark(self, scope, kind, identifier):
        try:
            self.db.execute('INSERT INTO seen VALUES (?,?,?)', (scope, kind, identifier))
        except sqlite3.IntegrityError as exc:
            raise PipelineError('Duplicate group ID or repeated gene membership in orthogroup/HOG table') from exc

    def close(self):
        self.db.close()

