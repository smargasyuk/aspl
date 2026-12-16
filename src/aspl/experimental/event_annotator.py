from collections import defaultdict
from typing import Any, TypeVar
import polars as pl
from ..transcripts import Transcript, TranslatableTranscript
from ..events import SpliceSite
from ..formatters import UnderscoreSeparated
from ..seq_utils import FastaFile
from .event_finder import SpliceSitePath, RawEvent

ufmt = UnderscoreSeparated()


def parse_transcript_file(transcript_fname: str, genome_fa: FastaFile):
    dft = pl.read_parquet(transcript_fname)
    entries = []
    for row in dft.iter_rows(named=True):
        cds_start = ufmt.parse(row["cds_start"], SpliceSite)
        transcript_obj = ufmt.parse(row["transcript"], Transcript)
        transcript_t_obj = TranslatableTranscript(
            transcript_obj.splice_sites, cds_start, genome_fa
        )
        entries.append(
            {
                "transcript_id": row["transcript_id"],
                "gene_id": row["gene_id"],
                "transcript_obj": transcript_t_obj,
            }
        )
    return entries


def build_transcript_dicts(transcripts) -> defaultdict[SpliceSite, list[str]]:
    site_transcript_dict = defaultdict(list)
    for t in transcripts:
        for s in t["transcript_obj"].splice_sites:
            site_transcript_dict[s].append((t["transcript_id"]))
    return site_transcript_dict


def find_sublist_index(main_list, target):
    n = len(target)
    for i in range(len(main_list) - n + 1):
        if main_list[i : i + n] == target:
            return i
    return None


T = TypeVar("T", Transcript, TranslatableTranscript)


def insert_event_to_transcript(
    event: RawEvent, transcript: T, path_idx, path_idx_in_transcript
) -> list[T]:
    len_to_replace = len(event.paths[path_idx])
    return [
        transcript.replace_at_position(
            list(path), path_idx_in_transcript, len_to_replace
        )
        for path in event.paths
    ]


class TranscriptSet:
    transcripts: dict[str, TranslatableTranscript]
    site_transcript_dict: dict[SpliceSite, list[str]]

    def __init__(self, entries):
        self.transcripts = {e["transcript_id"]: e["transcript_obj"] for e in entries}
        self.site_transcript_dict = build_transcript_dicts(entries)

    @classmethod
    def from_transcript_file(cls, fname: str, genome_fname: str):
        genome_fa = FastaFile(genome_fname)
        entries = parse_transcript_file(fname, genome_fa)
        return cls(entries)

    def insert_path_into_transcripts(self, path: SpliceSitePath):
        candidate_transcripts = set(self.site_transcript_dict[path[0]]) & set(
            self.site_transcript_dict[path[-1]]
        )
        results: list[tuple[str, int]] = []
        for ct_id in candidate_transcripts:
            idx = find_sublist_index(self.transcripts[ct_id].splice_sites, path)
            if idx is None:
                continue
            results.append((ct_id, idx))
        return results

    def get_transcript_by_id(self, transcript_id: str):
        return self.transcripts[transcript_id]

    def _get_event_nmd_after_insertion(
        self,
        event: RawEvent,
        transcript_id: str,
        path_idx: int,
        path_idx_in_transcript: int,
    ):
        new_transcripts = insert_event_to_transcript(
            event, self.transcripts[transcript_id], path_idx, path_idx_in_transcript
        )
        return [t.is_poison() for t in new_transcripts]

    def insert_event_paths_and_get_nmd(self, event: RawEvent) -> list[dict[str, Any]]:
        results = []
        for path_idx, path in enumerate(event.paths):
            insertions = self.insert_path_into_transcripts(path)
            for transcript_id, path_idx_in_transcript in insertions:
                nmd_status = self._get_event_nmd_after_insertion(
                    event, transcript_id, path_idx, path_idx_in_transcript
                )
                results.append(
                    {
                        "path_idx": path_idx,
                        "transcript_id": transcript_id,
                        "nmd_status": nmd_status,
                    }
                )
        return results
