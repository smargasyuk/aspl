from aspl.events import CassetteExon, SpliceJunction, SpliceSite, CoordinateSystem, Exon
from aspl.transcripts import Transcript
from aspl.formatters import UnderscoreSeparated, AutoEventFormatter, Bed12Formatter
from aspl.events_generic import cassette_exon_to_event

test_ce = "chr1_10_20_30_40_-"
formatter = UnderscoreSeparated()


def test_cassette_exon():
    assert test_ce == formatter.format(formatter.parse(test_ce, CassetteExon))


def test_junction():
    sj1 = "chr1_10_40_-"
    assert sj1 == formatter.format(formatter.parse(sj1, SpliceJunction))


def test_site():
    ss1 = "chr1_10_-"
    assert ss1 == formatter.format(formatter.parse(ss1, SpliceSite))


def test_site_ipsa_format():
    ss1 = "chr1_10_-_D"
    formatter = UnderscoreSeparated(include_site_type=True)
    assert ss1 == formatter.format(formatter.parse(ss1, SpliceSite))


def test_site_coordinate_systems():
    ss1 = "chr1_9_-_D"
    formatter = UnderscoreSeparated(
        coordinate_system=CoordinateSystem.ZERO_BASED, include_site_type=True
    )
    assert formatter.parse(ss1, SpliceSite).coord == 10


def test_ce_site_relation():
    ss1 = "chr1_40_-_D"
    formatter = UnderscoreSeparated(include_site_type=True)
    assert formatter.parse(test_ce, CassetteExon).siteA == formatter.parse(
        ss1, SpliceSite
    )


def test_transcript():
    t1 = "chr7_127228465_127228619_127229137_127229217_127229539_127229648_127230120_127230191_127231017_127231142_127231267_127231754_-"
    assert t1 == formatter.format(formatter.parse(t1, Transcript))


def test_exon():
    e1 = "chr7_127228465_127228619_-"
    assert e1 == formatter.format(formatter.parse(e1, Exon))


def test_auto_event_formatter_ce():
    e1 = "CE:" + test_ce
    afmt = AutoEventFormatter()
    assert afmt.parse(e1) == cassette_exon_to_event(
        formatter.parse(test_ce, CassetteExon)
    )
    assert afmt.format(afmt.parse(e1)) == "Ev1:chr1|10|40|-|2|53:5353|40,10:40,30,20,10"


def test_auto_event_formatter_roundtrip():
    e1 = "Ev1:chr1|10|40|-|2|53:5353|40,10:40,30,20,10"
    afmt = AutoEventFormatter()
    assert afmt.format(afmt.parse(e1)) == e1

def test_bfmt_ce():
    ufmt = UnderscoreSeparated()
    bfmt = Bed12Formatter()

    assert bfmt.format(ufmt.parse(test_ce, CassetteExon)) == 'chr1\t7\t42\tchr1_10_20_30_40_-\t0\t-\t7\t42\t0,0,0\t3\t3,11,3\t0,12,32'


def test_bfmt_sj():
    ufmt = UnderscoreSeparated()
    bfmt = Bed12Formatter()

    e1 = ufmt.parse(test_ce, CassetteExon)
    sj = SpliceJunction(e1.siteA, e1.siteD)
    assert bfmt.format(sj) == 'chr1\t7\t42\tchr1_10_40_-\t0\t-\t7\t42\t0,0,0\t2\t3,3\t0,32'

def test_bfmt_exon():
    ufmt = UnderscoreSeparated()
    bfmt = Bed12Formatter()

    e1 = ufmt.parse(test_ce, CassetteExon)
    sj = Exon(e1.siteB, e1.siteC)
    assert bfmt.format(sj) == 'chr1\t19\t30\tchr1_20_30_-\t0\t-\t19\t30\t0,0,0\t1\t11\t0'