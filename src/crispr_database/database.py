import json
import sqlite3
from typing import Any


class ScreenDatabase:
    def __init__(self, db_path: str, batch_size: int = 25000):
        self.conn = sqlite3.connect(db_path)
        self.cur = self.conn.cursor()
        self.batch_size = batch_size
        self._buffers: dict[str, list[dict[str, Any]]] = {
            "metadata": [],
            "guide_counts": [],
            "rna_counts": [],
        }

        self.cur.execute("PRAGMA journal_mode = WAL;")
        self.cur.execute("PRAGMA synchronous = NORMAL;")
        self._create_tables()

    def _create_tables(self):
        self.cur.executescript("""
            CREATE TABLE IF NOT EXISTS metadata (
                full_cell_id  TEXT PRIMARY KEY,
                genome_wide   TEXT,
                fitness_genes TEXT,
                pool_id       TEXT,
                day_id        TEXT,
                inlet_id      TEXT,
                cell_id       TEXT,
                batch_id      TEXT,
                cell_line_id  TEXT,
                gene_id       TEXT,
                guide_id      TEXT
            );

            CREATE TABLE IF NOT EXISTS guide_counts (
                cell_id         TEXT,
                gene_id         TEXT,
                guide_probe_id  TEXT,
                counts          INTEGER
            );

            CREATE TABLE IF NOT EXISTS rna_counts (
                cell_id       TEXT,
                gene_id       TEXT,
                ensg_id  TEXT,
                counts        INTEGER
            );
        """)
        self.conn.commit()

    def insert_metadata(self, row: dict[str, Any]):
        self._buffers["metadata"].append(row)
        if len(self._buffers["metadata"]) >= self.batch_size:
            self._flush_metadata()

    def insert_guides(self, rows: list[dict[str, Any]]):
        self._buffers["guide_counts"].extend(rows)
        if len(self._buffers["guide_counts"]) >= self.batch_size:
            self._flush_guides()

    def insert_rna(self, rows: list[dict[str, Any]]):
        self._buffers["rna_counts"].extend(rows)
        if len(self._buffers["rna_counts"]) >= self.batch_size:
            self._flush_rna()

    def _flush_metadata(self):
        if self._buffers["metadata"]:
            self.cur.executemany("""
                INSERT OR IGNORE INTO metadata VALUES (
                    :full_cell_id, :genome_wide, :fitness_genes, :pool_id,
                    :day_id, :inlet_id, :cell_id, :batch_id,
                    :cell_line_id, :gene_id, :guide_id
                )
            """, self._buffers["metadata"])
            self._buffers["metadata"].clear()

    def _flush_guides(self):
        if self._buffers["guide_counts"]:
            self.cur.executemany("""
                INSERT INTO guide_counts VALUES (
                    :cell_id, :gene_id, :guide_probe_id, :counts
                )
            """, self._buffers["guide_counts"])
            self._buffers["guide_counts"].clear()

    def _flush_rna(self):
        if self._buffers["rna_counts"]:
            self.cur.executemany("""
                INSERT INTO rna_counts VALUES (
                    :cell_id, :gene_id, :ensg_id, :counts
                )
            """, self._buffers["rna_counts"])
            self._buffers["rna_counts"].clear()

    def flush_all(self):
        self._flush_metadata()
        self._flush_guides()
        self._flush_rna()
        self.conn.commit()

    def align_and_index(self, drop_unaligned: bool = False):
        """Flush remaining rows, index cell_ids, and align across all 3 tables."""
        self.flush_all()

        self.cur.executescript("""
            CREATE INDEX IF NOT EXISTS idx_guide_cell ON guide_counts(cell_id);
            CREATE INDEX IF NOT EXISTS idx_rna_cell ON rna_counts(cell_id);

            CREATE VIEW IF NOT EXISTS aligned_cells AS
            SELECT m.*
            FROM metadata m
            WHERE EXISTS (SELECT 1 FROM guide_counts g WHERE g.cell_id = m.full_cell_id)
              AND EXISTS (SELECT 1 FROM rna_counts r WHERE r.cell_id = m.full_cell_id);
        """)

        if drop_unaligned:
            self.cur.executescript("""
                DELETE FROM metadata WHERE full_cell_id NOT IN (SELECT full_cell_id FROM aligned_cells);
                DELETE FROM guide_counts WHERE cell_id NOT IN (SELECT full_cell_id FROM aligned_cells);
                DELETE FROM rna_counts WHERE cell_id NOT IN (SELECT full_cell_id FROM aligned_cells);
            """)

        self.conn.commit()

    def materialize_sparse_cells(self, drop_raw_counts: bool = False):
        """
        Precompute sparsified RNA & Guide arrays per aligned cell into `cell_features`.
        Uses single-pass ordered scans so all arrays align 1-to-1 per cell.
        """
        self.align_and_index(drop_unaligned=False)

        self.cur.executescript("""
            DROP TABLE IF EXISTS cell_features;

            CREATE TABLE cell_features (
                idx             INTEGER PRIMARY KEY AUTOINCREMENT,
                full_cell_id    TEXT UNIQUE,
                genome_wide     TEXT,
                fitness_genes   TEXT,
                pool_id         TEXT,
                day_id          TEXT,
                inlet_id        TEXT,
                cell_id         TEXT,
                batch_id        TEXT,
                cell_line_id    TEXT,
                gene_id         TEXT,
                guide_id        TEXT,
                rna_genes       TEXT,
                ensg_ids   TEXT,
                rna_counts      TEXT,
                guide_genes     TEXT,
                guide_probe_ids TEXT,
                guide_counts    TEXT
            );
        """)

        # 1. Load aligned metadata into memory keyed by full_cell_id
        meta_rows = self.cur.execute("SELECT * FROM aligned_cells").fetchall()
        cols = [desc[0] for desc in self.cur.description]
        cells: dict[str, dict[str, Any]] = {}

        for row in meta_rows:
            record = dict(zip(cols, row))
            record["rna_genes"] = []
            record["ensg_ids"] = []
            record["rna_counts"] = []
            record["guide_genes"] = []
            record["guide_probe_ids"] = []
            record["guide_counts"] = []
            cells[record["full_cell_id"]] = record

        # 2. Single-pass scan over rna_counts to append nonzero entries
        for cell_id, gene_id, probe_id, count in self.cur.execute(
            "SELECT cell_id, gene_id, ensg_id, counts FROM rna_counts"
        ):
            if cell_id in cells:
                c = cells[cell_id]
                c["rna_genes"].append(gene_id)
                c["ensg_ids"].append(probe_id)
                c["rna_counts"].append(count)

        # 3. Single-pass scan over guide_counts to append nonzero entries
        for cell_id, gene_id, probe_id, count in self.cur.execute(
            "SELECT cell_id, gene_id, guide_probe_id, counts FROM guide_counts"
        ):
            if cell_id in cells:
                c = cells[cell_id]
                c["guide_genes"].append(gene_id)
                c["guide_probe_ids"].append(probe_id)
                c["guide_counts"].append(count)

        # 4. Serialize arrays to JSON and batch-insert into `cell_features`
        records_to_insert = []
        for record in cells.values():
            record["rna_genes"] = json.dumps(record["rna_genes"])
            record["ensg_ids"] = json.dumps(record["ensg_ids"])
            record["rna_counts"] = json.dumps(record["rna_counts"])
            record["guide_genes"] = json.dumps(record["guide_genes"])
            record["guide_probe_ids"] = json.dumps(record["guide_probe_ids"])
            record["guide_counts"] = json.dumps(record["guide_counts"])
            records_to_insert.append(record)

            if len(records_to_insert) >= self.batch_size:
                self._insert_feature_batch(records_to_insert)
                records_to_insert.clear()

        if records_to_insert:
            self._insert_feature_batch(records_to_insert)

        if drop_raw_counts:
            self.cur.executescript("""
                DROP TABLE rna_counts;
                DROP TABLE guide_counts;
                VACUUM;
            """)

        self.conn.commit()

    def _insert_feature_batch(self, batch: list[dict[str, Any]]):
        self.cur.executemany("""
            INSERT INTO cell_features (
                full_cell_id, genome_wide, fitness_genes, pool_id,
                day_id, inlet_id, cell_id, batch_id,
                cell_line_id, gene_id, guide_id,
                rna_genes, ensg_ids, rna_counts,
                guide_genes, guide_probe_ids, guide_counts
            ) VALUES (
                :full_cell_id, :genome_wide, :fitness_genes, :pool_id,
                :day_id, :inlet_id, :cell_id, :batch_id,
                :cell_line_id, :gene_id, :guide_id,
                :rna_genes, :ensg_ids, :rna_counts,
                :guide_genes, :guide_probe_ids, :guide_counts
            )
        """, batch)

    def reset_rna_table(self):
        """Drop and recreate only the rna_counts table, leaving metadata and guide_counts intact."""
        self._buffers["rna_counts"].clear()
        self.cur.executescript("""
            DROP TABLE IF EXISTS rna_counts;
            DROP INDEX IF EXISTS idx_rna_cell;

            CREATE TABLE rna_counts (
                cell_id  TEXT,
                gene_id  TEXT,
                ensg_id  TEXT,
                counts   INTEGER
            );
        """)
        self.conn.commit()

    def close(self):
        self.flush_all()
        self.conn.close()
