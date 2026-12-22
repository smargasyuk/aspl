from io import StringIO
import polars as pl
from aspl.experimental.mapper import SiteTableMapper
from aspl.events_generic import RawEvent, EventFormatter

efmt = EventFormatter()

test_mapping_table = pl.read_json(
    StringIO(
        '[{"S1":"chr17_76735157_-","S2":"chr11_116741786_-"},{"S1":"chr17_76735771_-","S2":"chr11_116742473_-"},{"S1":"chr17_76735874_-","S2":"chr11_116742576_-"},{"S1":"chr17_76736153_-","S2":"chr11_116742846_-"}]'
    )
)


def test_mapper():
    stm = SiteTableMapper.parse_site_file(test_mapping_table)

    ev1 = efmt.parse(
        "chr17\t76735158\t76736154\t-\t2\t53:5353\t76736154,76735158:76736154,76735875,76735772,76735158"
    )
    ev2 = efmt.parse(
        "chr11\t116741787\t116742847\t-\t2\t53:5353\t116742847,116741787:116742847,116742577,116742474,116741787"
    )
    assert stm.map_raw_event(ev1) == ev2


def test_mapper_failure():
    stm = SiteTableMapper.parse_site_file(test_mapping_table)
    ev1 = efmt.parse(
        "chr17\t76735158\t76736155\t-\t2\t53:5353\t76736155,76735158:76736155,76735875,76735772,76735158"
    )
    assert stm.map_raw_event(ev1) is None
