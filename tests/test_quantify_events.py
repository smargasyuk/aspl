import polars as pl
from aspl.event_quantifier import get_isoform_fraction
from aspl.events_generic import RawEvent, EventFormatter


class TestConnector:
    def get_junctions_counts(*args, **kwargs):
        return pl.DataFrame(
            [
                {"fname": "sampleA", "junction_id": "chr1_10_20_+", "total_count": 10},
                {"fname": "sampleA", "junction_id": "chr1_30_40_+", "total_count": 20},
                {"fname": "sampleA", "junction_id": "chr1_10_40_+", "total_count": 40},
            ]
        )


def test_ce_isoform_fraction_min():
    event_formatter = EventFormatter()
    test_event = event_formatter.parse("chr1\t10\t40\t+\t2\t53:5353\t10,40:10,20,30,40")

    assert get_isoform_fraction(test_event, TestConnector())["PSI"].item() == 10 / 50


def test_ce_isoform_fraction_mean():
    event_formatter = EventFormatter()
    test_event = event_formatter.parse("chr1\t10\t40\t+\t2\t53:5353\t10,40:10,20,30,40")

    jxn_agg_func = lambda e: e.list.mean()
    isoform_fraction = get_isoform_fraction(
        test_event, TestConnector(), jxn_agg_func=jxn_agg_func
    )["PSI"].item()
    assert isoform_fraction == 15 / 55


def test_as_isoform_fraction_undirected():
    event_formatter = EventFormatter()
    test_event = event_formatter.parse("chr1\t10\t50\t+\t2\t535:535\t10,40,50:10,20,50")
    # define what is the target isoform for alternative sites
    assert get_isoform_fraction(test_event, TestConnector())["PSI"].item() in [0.8, 0.2]


# only one junction is present, so PSI should be 0 if the count list was padded properly
def test_padding():
    event_formatter = EventFormatter()
    test_event = event_formatter.parse("chr1\t10\t40\t+\t2\t53:5353\t10,40:10,15,30,40")
    assert get_isoform_fraction(test_event, TestConnector())["PSI"].item() == 0
