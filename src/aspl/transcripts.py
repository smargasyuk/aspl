from dataclasses import dataclass, replace
from typing import Self, TypeVar
from collections.abc import Sequence
from . import events
import itertools
from .seq_utils import translate_with_splice_marks, is_poison_by_50nt, FastaFile
from .transcript_coord_utils import _cut_exon_twosites

T = TypeVar("T")


def get_windows(data: Sequence[T], size: int, step: int):
    for i in range(0, len(data) - size + 1, step):
        yield data[i : i + size]


@dataclass(frozen=True)
class Transcript:
    splice_sites: tuple[events.SpliceSite, ...]  # treats terminal sites as splice sites

    @property
    def splice_site_types(self):
        return itertools.cycle(
            [events.SpliceSiteType.ACCEPTOR, events.SpliceSiteType.DONOR]
        )

    @classmethod
    def from_exons(cls, exons: Sequence[events.Exon]) -> Self:
        return cls(splice_sites=tuple(ss for e in exons for ss in e.splice_sites))

    @classmethod
    def from_splice_sites(cls, splice_sites: Sequence[events.SpliceSite]) -> Self:
        return cls(tuple(splice_sites))

    def get_sites_sorted_by_coordinate(self):
        sites = self.splice_sites
        if sites[0].strand == events.Strand.MINUS:
            sites = sites[::-1]
        return sites

    def is_valid(self) -> bool:
        result = True
        result &= len(self.splice_sites) % 2 == 0
        for ss, sst in zip(self.splice_sites, self.splice_site_types):
            result &= ss.type == sst
        result &= len(set(ss.seqname for ss in self.splice_sites)) == 1
        result &= len(set(ss.strand for ss in self.splice_sites)) == 1

        if not result:
            return False

        for s1, s2 in zip(self.splice_sites, self.splice_sites[1:]):
            result &= ((s1.coord <= s2.coord) & (s1.strand == events.Strand.PLUS)) | (
                (s1.coord >= s2.coord) & (s1.strand == events.Strand.MINUS)
            )
        return result

    def iter_exons_w_flanking(self):
        for site_group in get_windows(self.splice_sites[1:-1], 4, 2):
            yield events.CassetteExon.from_splice_sites(list(site_group))

    def iter_exon_skipping_introns(self):
        for site_group in get_windows(self.splice_sites[1:-1], 4, 2):
            yield events.SpliceJunction(site_group[0], site_group[3])

    def iter_exons(self):
        ss_iter = iter(self.splice_sites)
        ss_pairs = zip(ss_iter, ss_iter)

        for s1, s2 in ss_pairs:
            yield events.Exon(s1, s2)

    def iter_introns(self):
        ss_iter = iter(self.splice_sites[1:-1])
        ss_pairs = zip(ss_iter, ss_iter)

        for s1, s2 in ss_pairs:
            yield events.SpliceJunction(s1, s2)

    def replace_at_position(
        self, new_path: Sequence[events.SpliceSite], start_idx: int, len_to_replace: int
    ):
        """Replaces a group of splice sites starting at start_idx and spanning len_to_replace with another group new_path"""
        new_splice_sites = [
            *self.splice_sites[:start_idx],
            *new_path,
            *self.splice_sites[start_idx + len_to_replace :],
        ]
        return replace(self, splice_sites=tuple(new_splice_sites))

    def cut(
        self,
        s1: events.SpliceSite | None,
        s2: events.SpliceSite | None,
    ):
        """s1 and s2 are cut points in genomic coordinates, ordered 5' to 3' in transcript direction."""
        exons_new = [_cut_exon_twosites(e, s1, s2) for e in self.iter_exons()]
        return replace(
            self,
            splice_sites=[
                ss for e in exons_new if e is not None for ss in e.splice_sites
            ],
        )


@dataclass(frozen=True)
class TranslatableTranscript(Transcript):
    cds_start: events.SpliceSite
    genome_fa: FastaFile

    def translate_with_splice_marks(self) -> str:
        transcript_cut = self.cut(self.cds_start, None)
        return translate_with_splice_marks(transcript_cut.iter_exons(), self.genome_fa)

    def is_poison(self):
        translated_seq = self.translate_with_splice_marks()
        return is_poison_by_50nt(translated_seq)
