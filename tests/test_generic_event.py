from aspl.events_generic import RawEvent, EventFormatter, _cassette_exon_to_event
from aspl.events import SpliceSite, SpliceSiteType, Strand, CassetteExon
from aspl.formatters import UnderscoreSeparated
from dataclasses import replace

test_event = RawEvent(
    node1=SpliceSite(
        seqname="chrX", coord=276394, strand=Strand.PLUS, type=SpliceSiteType.DONOR
    ),
    node2=SpliceSite(
        seqname="chrX", coord=284167, strand=Strand.PLUS, type=SpliceSiteType.ACCEPTOR
    ),
    paths=(
        (
            SpliceSite(
                seqname="chrX",
                coord=276394,
                strand=Strand.PLUS,
                type=SpliceSiteType.DONOR,
            ),
            SpliceSite(
                seqname="chrX",
                coord=284167,
                strand=Strand.PLUS,
                type=SpliceSiteType.ACCEPTOR,
            ),
        ),
        (
            SpliceSite(
                seqname="chrX",
                coord=276394,
                strand=Strand.PLUS,
                type=SpliceSiteType.DONOR,
            ),
            SpliceSite(
                seqname="chrX",
                coord=281482,
                strand=Strand.PLUS,
                type=SpliceSiteType.ACCEPTOR,
            ),
            SpliceSite(
                seqname="chrX",
                coord=281684,
                strand=Strand.PLUS,
                type=SpliceSiteType.DONOR,
            ),
            SpliceSite(
                seqname="chrX",
                coord=284167,
                strand=Strand.PLUS,
                type=SpliceSiteType.ACCEPTOR,
            ),
        ),
    ),
)


def test_path_sorting():
    fmt = EventFormatter()
    e1 = test_event
    e2 = replace(e1, paths=e1.paths[::-1])

    assert e1 == e2  # the paths are sorted by RawEvent.__post_init__
    assert fmt.format(e1) == fmt.format(e2)


def test_exact_representation():
    fmt = EventFormatter()
    e1 = test_event

    assert (
        fmt.format(e1)
        == "chrX\t276394\t284167\t+\t2\t53:5353\t276394,284167:276394,281482,281684,284167"
    )


def test_round_trip():
    fmt = EventFormatter()
    e1 = test_event
    e2 = replace(e1, paths=e1.paths[::-1])

    assert e1 == fmt.parse(fmt.format(e1))
    assert e2 == fmt.parse(fmt.format(e2))


def test_event_id():
    e1 = test_event
    true_event_id = "f70bd9fa71ef201a2b48c403a2607124"
    assert e1.event_id == true_event_id


def test_ce_conversion():
    e1 = test_event
    ufmt = UnderscoreSeparated()
    ce = ufmt.parse("chrX_276394_281482_281684_284167_+", CassetteExon)
    assert _cassette_exon_to_event(ce) == e1


def test_ce_conversion_minus():
    fmt = EventFormatter()
    e2_str = (
        "chrX\t276394\t284167\t-\t2\t53:5353\t284167,276394:284167,281684,281482,276394"
    )
    e2 = fmt.parse(e2_str)

    ufmt = UnderscoreSeparated()
    ce = ufmt.parse("chrX_276394_281482_281684_284167_-", CassetteExon)
    assert _cassette_exon_to_event(ce) == e2
