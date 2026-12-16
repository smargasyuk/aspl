from dataclasses import dataclass, field
from ..transcripts import Transcript, get_windows
from collections import Counter, UserList
import itertools
from ..events import SpliceSite, SpliceJunction, SpliceSiteType, Strand
import networkx as nx
from networkx.algorithms.connectivity import build_auxiliary_node_connectivity
from networkx.algorithms.flow.utils import build_residual_network


class SpliceSitePath(UserList[SpliceSite]):
    def __lt__(self, other):
        if not isinstance(other, SpliceSitePath):
            return NotImplemented
        if len(self.data) != len(other.data):
            return len(self.data) < len(other.data)
        for ss, so in zip(self.data, other.data):
            if ss != so:
                return ss < so
        return False


site_type_to_digit = {
    SpliceSiteType.DONOR: "5",
    SpliceSiteType.ACCEPTOR: "3",
}

digit_to_site_type = {
    "5": SpliceSiteType.DONOR,
    "3": SpliceSiteType.ACCEPTOR,
}

digit_to_site_type_inverted = {
    "5": SpliceSiteType.ACCEPTOR,
    "3": SpliceSiteType.DONOR,
}


@dataclass
class RawEvent:
    node1: SpliceSite
    node2: SpliceSite
    paths: list[SpliceSitePath]


@dataclass
class EventFormatter:
    separator: str = "\t"
    invert_site_notation: bool = False

    def format(self, as_event: RawEvent) -> str:
        paths_sorted = sorted(as_event.paths)
        fields = [""] * 7
        first_path = as_event.paths[0]
        first_path_first_site = first_path[0]

        fields[0] = first_path_first_site.seqname
        fields[1] = str(min(first_path[0].coord, first_path[-1].coord))
        fields[2] = str(max(first_path[0].coord, first_path[-1].coord))
        fields[3] = first_path_first_site.strand
        fields[4] = str(len(as_event.paths))

        fields[5] = ":".join(
            "".join(site_type_to_digit[ss.type] for ss in path) for path in paths_sorted
        )
        fields[6] = ":".join(
            ",".join(str(ss.coord) for ss in path) for path in paths_sorted
        )
        return self.separator.join(fields)

    def _parse_list(self, fields: list[str]):
        seqname = fields[0]
        strand = Strand(fields[3])
        site_type_dict = (
            digit_to_site_type_inverted
            if self.invert_site_notation
            else digit_to_site_type
        )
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
            path = SpliceSitePath()
            for path_coord, path_site_type in zip(
                path_coords[path_idx], path_site_types[path_idx]
            ):
                path.append(SpliceSite(seqname, path_coord, strand, path_site_type))
            paths.append(path)
        return RawEvent(paths[0][0], paths[0][-1], paths)

    def parse(self, as_event_str: str) -> RawEvent:
        fields = as_event_str.split(self.separator)
        return self._parse_list(fields)


def get_edges_from_transcript(t: Transcript):
    return [(sj.donor_site, sj.acceptor_site) for sj in t.iter_introns()] + [
        (exon.siteB, exon.siteC) for exon in t.iter_exons()
    ]


@dataclass
class Gene:
    name: str
    graph: "nx.DiGraph[SpliceSite]"

    def get_branchpoints(self) -> tuple[set[SpliceSite], set[SpliceSite]]:
        branchpoints_in = [n for n, d in self.graph.in_degree() if d > 1]
        branchpoints_out = [n for n, d in self.graph.out_degree() if d > 1]
        return set(branchpoints_in), set(branchpoints_out)

    def __get_all_paths_between_nodes(
        self, node_a: SpliceSite, node_b: SpliceSite, cutoff: int = 5
    ):
        try:
            paths = [
                SpliceSitePath(p)
                for p in nx.all_simple_paths(self.graph, node_a, node_b, cutoff=cutoff)
            ]
        except nx.NetworkXNoPath:
            return None
        if len(paths) <= 1:
            return None
        return RawEvent(node1=node_a, node2=node_b, paths=paths)

    def __get_ndj_paths_between_nodes(
        self, node_a: SpliceSite, node_b: SpliceSite, H, R
    ):
        try:
            paths = [
                SpliceSitePath(p)
                for p in nx.node_disjoint_paths(
                    self.graph, node_a, node_b, auxiliary=H, residual=R
                )
            ]
        except nx.NetworkXNoPath:
            return None
        if len(paths) <= 1:
            return None
        return RawEvent(node1=node_a, node2=node_b, paths=paths)

    def __iter_branchpoint_pairs(self):
        top_order: list[SpliceSite] = list(nx.topological_sort(self.graph))
        branchpoints_in, branchpoints_out = self.get_branchpoints()
        return filter(
            lambda pair: pair[0] in branchpoints_out and pair[1] in branchpoints_in,
            itertools.combinations(top_order, 2),
        )

    def get_events(self, method: str = "all") -> list[RawEvent]:
        if method == "ndj":
            G = self.graph
            H: "nx.DiGraph[SpliceSite]" = build_auxiliary_node_connectivity(G)
            R: "nx.DiGraph[SpliceSite]" = build_residual_network(H, "capacity")
            results_all = [
                self.__get_ndj_paths_between_nodes(a, b, H, R)
                for a, b in self.__iter_branchpoint_pairs()
            ]
        else:
            results_all = [
                self.__get_all_paths_between_nodes(a, b)
                for a, b in self.__iter_branchpoint_pairs()
            ]
        return [e for e in results_all if e is not None]
