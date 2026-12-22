from os import sep

from .events import CassetteExon, SpliceJunction, SpliceSite, Exon
from .events import Strand, CoordinateSystem, SpliceSiteType
from .transcripts import Transcript, get_windows
from .events_generic import (
    EventFormatter,
    RawEvent,
    SpliceSitePath,
    cassette_exon_to_event,
    splice_site_key,
)
from dataclasses import dataclass, field, replace
from typing import TypeVar, cast
from collections.abc import Sequence
import itertools

T = TypeVar("T", CassetteExon, SpliceJunction, SpliceSite, Exon, Transcript)


@dataclass
class UnderscoreSeparated:
    coordinate_system: CoordinateSystem = CoordinateSystem.ONE_BASED
    include_site_type: bool = False

    def format(
        self, value: CassetteExon | SpliceJunction | SpliceSite | Exon | Transcript
    ) -> str:
        if not value.is_valid():
            raise ValueError("Event must be valid")
        sites = value.get_sites_sorted_by_coordinate()
        coords = [site.coord for site in sites]
        # add proper checks?
        is_splice_site = len(coords) == 1

        if is_splice_site and self.coordinate_system == CoordinateSystem.ZERO_BASED:
            coords[0] = coords[0] - 1
        fields = [sites[0].seqname] + [str(c) for c in coords] + [sites[0].strand]
        if is_splice_site and self.include_site_type:
            fields += [sites[0].type]
        return "_".join(fields)

    # seqname should not contain any underscores, needed for transcripts
    def parse(self, input: str, target_type: type[T]) -> T:
        match target_type:

            case t if t is SpliceSite:
                if self.include_site_type:
                    seqname, coord, strand, site_type = input.rsplit("_", maxsplit=3)
                    site_type = SpliceSiteType(site_type)
                else:
                    seqname, coord, strand = input.rsplit("_", maxsplit=2)
                    site_type = SpliceSiteType.UNKNOWN

                coord = int(coord)
                if self.coordinate_system == CoordinateSystem.ZERO_BASED:
                    coord += 1

                strand = Strand(strand)
                output = SpliceSite(seqname, coord, strand, site_type)
                return cast(T, output)

            case t:
                fields = input.split("_")
                strand = Strand(fields[-1])
                seqname = fields[0]
                coords = [int(f) for f in fields[1:-1]]
                if strand == Strand.MINUS:
                    coords = coords[::-1]
                if t is Transcript:
                    splice_site_types = itertools.cycle(
                        [SpliceSiteType.ACCEPTOR, SpliceSiteType.DONOR]
                    )
                else:
                    splice_site_types = t.splice_site_types
                sites = [
                    SpliceSite(seqname, coord, strand, sst)
                    for coord, sst in zip(coords, splice_site_types)
                ]
                output = t.from_splice_sites(sites)
                return cast(T, output)

            # case _:
            #     raise TypeError(f"Unsupported type: {target_type}")


@dataclass
class Bed12Formatter:
    intron_flanks_length: int = 3
    BED12TEMPLATE = "{chrom}\t{chromStart}\t{chromEnd}\t{name}\t{score}\t{strand}\t{thickStart}\t{thickEnd}\t{itemRgb}\t{blockCount}\t{blockSizes}\t{blockStarts}"
    name_formatter = UnderscoreSeparated()

    def _format_paired_ss_path(self, sites: Sequence[SpliceSite]):
        """Format splice sites into BED12 record.

        Assumes ``sites`` are sorted by genomic coordinate and contain proper sequence of exons.
        """
        start_coord = sites[0].coord - 1
        end_coord = sites[-1].coord

        block_count = 0
        block_starts = []
        block_sizes = []
        for s1, s2 in get_windows(sites, 2, 2):
            block_count += 1
            block_starts.append(str(s1.coord - start_coord - 1))
            block_sizes.append(str(s2.coord - s1.coord + 1))
        return dict(
            chrom=sites[0].seqname,
            chromStart=start_coord,
            chromEnd=end_coord,
            name=".",
            score="0",
            strand=sites[0].strand,
            thickStart=start_coord,
            thickEnd=end_coord,
            itemRgb="0,0,0",
            blockCount=block_count,
            blockSizes=",".join(block_sizes),
            blockStarts=",".join(block_starts),
        )

    def _format_ss_path(self, sites: Sequence[SpliceSite]):
        """Format splice sites into BED12 record.

        Assumes ``sites`` are in transcript order.
        """
        sites = list(sites)
        if not sites:
            raise ValueError("sites must not be empty")
        if sites[0].type != SpliceSiteType.ACCEPTOR:
            new_site_coord = (
                sites[0].coord - (self.intron_flanks_length - 1)
                if sites[0].strand == Strand.PLUS
                else sites[0].coord + (self.intron_flanks_length - 1)
            )
            sites = [
                replace(sites[0], coord=new_site_coord, type=SpliceSiteType.ACCEPTOR)
            ] + sites
        if sites[-1].type != SpliceSiteType.DONOR:
            new_site_coord = (
                sites[-1].coord + (self.intron_flanks_length - 1)
                if sites[-1].strand == Strand.PLUS
                else sites[-1].coord - (self.intron_flanks_length - 1)
            )
            sites = sites + [
                replace(sites[-1], coord=new_site_coord, type=SpliceSiteType.DONOR)
            ]
        return self._format_paired_ss_path(sorted(sites, key=splice_site_key))

    def format(
        self,
        value: (
            CassetteExon
            | SpliceJunction
            | SpliceSite
            | Exon
            | Transcript
            | SpliceSitePath
        ),
        name: str | None = None,
        color: str = "0,0,0",
    ) -> str:
        match value:
            case SpliceSite():
                name = name if name is not None else self.name_formatter.format(value)
                start_coord = value.coord - 1
                end_coord = value.coord
                return self.BED12TEMPLATE.format(
                    chrom=value.seqname,
                    chromStart=start_coord,
                    chromEnd=end_coord,
                    name=name,
                    score="0",
                    strand=value.strand,
                    thickStart=start_coord,
                    thickEnd=end_coord,
                    itemRgb=color,
                    blockCount=1,
                    blockSizes=f"1",
                    blockStarts=f"0",
                )
            case Exon() | SpliceJunction() | CassetteExon() | Transcript():
                name = name if name is not None else self.name_formatter.format(value)
                bed12_dict = self._format_ss_path(value.splice_sites) | {
                    "name": name,
                    "itemRgb": color,
                }
                return self.BED12TEMPLATE.format(**bed12_dict)
            case tuple():
                name = name if name is not None else "."
                bed12_dict = self._format_ss_path(value) | {
                    "name": name,
                    "itemRgb": color,
                }
                return self.BED12TEMPLATE.format(**bed12_dict)
            case _:
                raise NotImplementedError


@dataclass
class AutoEventFormatter:
    ce_formatter: UnderscoreSeparated = field(default_factory=UnderscoreSeparated)
    re_formatter: EventFormatter = field(
        default_factory=lambda: EventFormatter(separator="|")
    )

    def parse(self, event_id: str):
        if event_id.startswith("Ev1:"):
            return self.re_formatter.parse(event_id.lstrip("Ev1:"))
        elif event_id.startswith("CE:"):
            return cassette_exon_to_event(
                self.ce_formatter.parse(event_id.lstrip("CE:"), CassetteExon)
            )
        else:
            raise NotImplementedError

    def format(self, event: RawEvent) -> str:
        return "Ev1:" + self.re_formatter.format(event)
