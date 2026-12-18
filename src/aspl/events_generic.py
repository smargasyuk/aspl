from dataclasses import dataclass
import hashlib
import json
from .events import CassetteExon, SpliceSite, SpliceSiteType, Strand, SpliceJunction
from .transcripts import get_windows

SpliceSitePath = tuple[SpliceSite, ...]


def get_junctions_from_path(path: SpliceSitePath):
    ss_seq = path if path[0].type == SpliceSiteType.DONOR else path[1:]
    for s1, s2 in get_windows(ss_seq, 2, 2):
        yield SpliceJunction(s1, s2)


site_type_to_digit = {
    SpliceSiteType.DONOR: "5",
    SpliceSiteType.ACCEPTOR: "3",
}


digit_to_site_type = {
    "5": SpliceSiteType.DONOR,
    "3": SpliceSiteType.ACCEPTOR,
}


def splice_site_key(ss: SpliceSite):
    return (ss.seqname, ss.coord, ss.strand, ss.type)


def path_key(path: SpliceSitePath):
    return (len(path), tuple(splice_site_key(ss) for ss in path))


@dataclass(frozen=True, slots=True)
class RawEvent:
    node1: SpliceSite
    node2: SpliceSite
    paths: tuple[SpliceSitePath, ...]

    def __post_init__(self):
        if not self.paths:
            raise ValueError("An event must contain at least one path")
        if self.node1.coord > self.node2.coord:
            raise ValueError("node1 must have the lower coordinate (node1 <= node2)")

        for path in self.paths:
            if len(path) < 2:
                raise ValueError("A path must contain at least two splice sites")
            if path[0] not in (self.node1, self.node2) or path[-1] not in (
                self.node1,
                self.node2,
            ):
                raise ValueError("All paths must share event boundaries")

        canonical_paths = tuple(sorted(set(self.paths), key=path_key))
        object.__setattr__(self, "paths", canonical_paths)

    def path_type_signature(self) -> str:
        return ":".join(
            "".join(site_type_to_digit[ss.type] for ss in path) for path in self.paths
        )

    @property
    def event_id(self) -> str:
        representation = {
            "node1": splice_site_key(self.node1),
            "node2": splice_site_key(self.node2),
            "paths": [[splice_site_key(ss) for ss in path] for path in self.paths],
        }

        serialized = json.dumps(
            representation,
            separators=(",", ":"),
            sort_keys=True,
        )

        digest = hashlib.sha256(serialized.encode("utf-8")).digest()
        return digest[:16].hex()

    @classmethod
    def from_paths(cls, paths: tuple[SpliceSitePath, ...]):
        sorted_path0_boundaries = sorted(
            [paths[0][0], paths[0][-1]], key=splice_site_key
        )
        return cls(sorted_path0_boundaries[0], sorted_path0_boundaries[1], tuple(paths))


def _cassette_exon_to_event(ce: CassetteExon) -> RawEvent:
    boundaries = sorted([ce.siteA, ce.siteD], key=splice_site_key)
    return RawEvent(
        boundaries[0],
        boundaries[1],
        (
            (ce.siteA, ce.siteD),
            (ce.siteA, ce.siteB, ce.siteC, ce.siteD),
        ),
    )


@dataclass
class EventFormatter:
    separator: str = "\t"

    def format(self, as_event: RawEvent) -> str:
        paths_sorted = as_event.paths
        fields = [""] * 7
        first_path = as_event.paths[0]
        first_path_first_site = first_path[0]

        fields[0] = first_path_first_site.seqname
        fields[1] = str(min(first_path[0].coord, first_path[-1].coord))
        fields[2] = str(max(first_path[0].coord, first_path[-1].coord))
        fields[3] = first_path_first_site.strand
        fields[4] = str(len(as_event.paths))

        fields[5] = as_event.path_type_signature()
        fields[6] = ":".join(
            ",".join(str(ss.coord) for ss in path) for path in paths_sorted
        )
        return self.separator.join(fields)

    def _parse_list(self, fields: list[str]):
        seqname = fields[0]
        strand = Strand(fields[3])
        site_type_dict = digit_to_site_type
        path_site_types = [
            [SpliceSiteType(site_type_dict[sst]) for sst in path]
            for path in fields[5].split(":")
        ]
        path_coords = [
            [int(sscoord) for sscoord in path.split(",")]
            for path in fields[6].split(":")
        ]

        paths = []
        for path_idx in range(int(fields[4])):
            path = []
            if len(path_coords[path_idx]) != len(path_site_types[path_idx]):
                raise ValueError(
                    "Path coordinates and site types have different lengths"
                )
            for path_coord, path_site_type in zip(
                path_coords[path_idx], path_site_types[path_idx]
            ):
                path.append(SpliceSite(seqname, path_coord, strand, path_site_type))
            paths.append(tuple(path))

        # The coordinate columns from the table are not used; the boundaries are extracted from paths instead
        sorted_path0_boundaries = sorted(
            [paths[0][0], paths[0][-1]], key=splice_site_key
        )
        return RawEvent(
            sorted_path0_boundaries[0], sorted_path0_boundaries[1], tuple(paths)
        )

    def parse(self, as_event_str: str) -> RawEvent:
        fields = as_event_str.split(self.separator)
        return self._parse_list(fields)
