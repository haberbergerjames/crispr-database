from abc import ABC, abstractmethod
import gzip
from typing import Iterator, Any

class GzipLineReader(ABC):
    """Abstract Class for GZipped Data Readers"""

    def __init__(self, filepath: str, encoding: str = "utf-8"):
        self.filepath = filepath
        self.encoding = encoding
        self._header: str | None = None

        # Read the header line on initialization
        with gzip.open(self.filepath, "rt", encoding=self.encoding) as f:
            first_line = f.readline()
            self._header = first_line.rstrip("\r\n") if first_line else None

    @abstractmethod
    def process_line(self, line: str) -> Any:
        """Transform a single raw line into a parsed value."""
        pass

    def __iter__(self) -> Iterator[Any]:
        """Iterate over the file and process each line."""
        with gzip.open(self.filepath, "rt", encoding=self.encoding) as f:
            next(f, None)  # Skip the header line
            for line in f:
                yield self.process_line(line.rstrip("\r\n"))

    @staticmethod
    def convert_cell_id(raw_cell_id: str) -> dict[str, str]:
        """Convert a raw cell_id to a dictionary of cell metadata."""
        genome_prefix, fitness_prefix, pool_prefix, full_cell_id, cell_number = raw_cell_id.replace(".", "-").split("-")
        day_id, inlet_id, cell_id = full_cell_id.split("_")

        return {
            # Full Cell Identification
            "full_cell_id": raw_cell_id,

            # Cell Information
            "genome_wide": genome_prefix,
            "fitness_genes": fitness_prefix,
            "pool_id": pool_prefix,
            "day_id": day_id,
            "inlet_id": inlet_id,
            "cell_id": ".".join([cell_id, cell_number]),
        }

    @staticmethod
    def remove_quotes(element: str) -> str:
        """remove quotes, common in this dataset""" 
        return element.strip('"')
    
    @staticmethod
    def resolve_gene_id(guide_id: str) -> str:
        """Splitter, takes last '-', since gene names can often include it."""
        return guide_id[:guide_id.rfind("-")]



class MetadataReader(GzipLineReader):
    """Metadata Reader for CRISPR-seq"""

    def resolve_gene_id(self, guide_id: str) -> str:
        if guide_id != "":
            return guide_id.split("_")[0]
        else: 
            return ""

    def process_line(self, line: str) -> Any:
        """Transform a single raw line into a parsed value."""
        cell_id, batch_id, guide_id, cell_line_id = line.split("\t")

        # Note: Likely does nothing, since guides convert to "Non-Targeting".
        gene_id = self.resolve_gene_id(guide_id)

        cell_metadata = self.convert_cell_id(cell_id)
        cell_metadata.update({
            # Batch
            "batch_id": batch_id,
            "cell_line_id": cell_line_id,
            
            # Target Information
            "gene_id": gene_id,
            "guide_id": guide_id,
        })

        return cell_metadata

    def __iter__(self) -> Iterator[Any]:
        with gzip.open(self.filepath, "rt", encoding=self.encoding) as f:
            next(f, None)  # Skip the header line
            for line in f:
                yield self.process_line(line.rstrip("\r\n"))



class GuideCountReader(GzipLineReader):
    """Guide Count Reader for CRISPR-seq"""
    
    def __init__(self, filepath: str, encoding: str = "utf-8"):
        self.filepath = filepath
        self.encoding = encoding
        self._header: str | None = None

        # Read the header line on initialization
        with gzip.open(self.filepath, "rt", encoding=self.encoding) as f:
            first_line = f.readline()
            self._header = first_line.rstrip("\r\n") if first_line else None

        self._header = self.process_header(self._header)

    def process_header(self, header: str) -> list[str]:
        stripped_quotation_header = list(map(self.remove_quotes, header.split(",")))
        return [
            self.convert_cell_id(x.replace(".", "-"))["full_cell_id"] if x != "" else ""
            for x in 
            stripped_quotation_header
        ]

    def process_line(self, line: str) -> Any:
        """Transform a single raw line into a parsed value."""
        counts = line.split(",")

        guide_id = self.remove_quotes(counts[0])
        gene_id = self.resolve_gene_id(guide_id)

        nonzero_counts = filter(lambda x: x[1] != '0', zip(self._header[1:], counts[1:]))

        return [
            {
                # Aligned cell id.
                # FIXME: Currently, doing this every time, should be done when processing the header.
                "cell_id": nzc[0],
                "gene_id": gene_id,
                "guide_probe_id": guide_id,
                "counts": int(nzc[1])
            }
            for nzc in nonzero_counts
        ]

    def __iter__(self) -> Iterator[Any]:
        with gzip.open(self.filepath, "rt", encoding=self.encoding) as f:
            next(f, None)  # Skip the header line
            for line in f:
                yield self.process_line(line.rstrip("\r\n"))



class RNACountReader(GzipLineReader):
    """RNA Count Reader for CRISPR-seq"""
    
    def __init__(self, filepath: str, encoding: str = "utf-8"):
        self.filepath = filepath
        self.encoding = encoding
        self._header: str | None = None

        # Read the header line on initialization
        with gzip.open(self.filepath, "rt", encoding=self.encoding) as f:
            first_line = f.readline()
            self._header = first_line.rstrip("\r\n") if first_line else None

        self._header = self.process_header(self._header)

    @staticmethod
    def convert_cell_id(raw_cell_id: str) -> dict[str, str]:
        """Convert a raw cell_id to a dictionary of cell metadata."""
        fitness_prefix, pool_prefix, full_cell_id, cell_number = raw_cell_id.replace(".", "-").split("-")
        day_id, inlet_id, cell_id = full_cell_id.split("_")

        return {
            # Full Cell Identification
            "full_cell_id": raw_cell_id,

            # Cell Information
            "fitness_genes": fitness_prefix,
            "pool_id": pool_prefix,
            "day_id": day_id,
            "inlet_id": inlet_id,
            "cell_id": ".".join([cell_id, cell_number]),
        }

    def process_header(self, header: str) -> list[str]:
        stripped_quotation_header = list(map(self.remove_quotes, header.split(",")))
        return [
            self.convert_cell_id(x.replace(".", "-"))["full_cell_id"] if x != "" else ""
            for x in 
            stripped_quotation_header
        ]

    @staticmethod
    def resolve_gene_id(guide_id: str) -> str:
        return guide_id[:guide_id.rfind("-")]

    def process_line(self, line: str) -> Any:
        """Transform a single raw line into a parsed value."""
        counts = line.split(",")

        ensg_id, gene_id, _ = counts[0].split(":")

        nonzero_counts = filter(lambda x: x[1] != '0', zip(self._header[1:], counts[1:]))

        return [
            {
                # Aligned cell id.
                "cell_id": nzc[0],
                "gene_id": gene_id,
                "ensg_id": ensg_id,
                "counts": int(nzc[1])
            }
            for nzc in nonzero_counts
        ]

    def __iter__(self) -> Iterator[Any]:
        with gzip.open(self.filepath, "rt", encoding=self.encoding) as f:
            next(f, None)  # Skip the header line
            for line in f:
                yield self.process_line(line.rstrip("\r\n"))