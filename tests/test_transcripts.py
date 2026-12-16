import aspl

def test_transcript_replace():
    ufmt = aspl.formatters.UnderscoreSeparated()
    transcript_str = "chr21_45265485_45265635_45267590_45267713_45269839_45270019_45277017_45277142_45278103_45278169_45282349_45282459_45283383_45283527_45285678_45285928_45287741_45287871_-"
    transcript = ufmt.parse(
        transcript_str, aspl.transcripts.Transcript
    )
    transcript_w_replacement = transcript.replace_at_position([], 1, 2)
    transcript2_str = "chr21_45265485_45265635_45267590_45267713_45269839_45270019_45277017_45277142_45278103_45278169_45282349_45282459_45283383_45283527_45285678_45287871_-"

    assert ufmt.format(transcript_w_replacement) == transcript2_str


def test_transcript_cut():
    ufmt = aspl.formatters.UnderscoreSeparated()
    transcript_str = "chr21_45265485_45265635_45267590_45267713_45269839_45270019_45277017_45277142_45278103_45278169_45282349_45282459_45283383_45283527_45285678_45285928_45287741_45287871_-"
    transcript = ufmt.parse(
        transcript_str, aspl.transcripts.Transcript
    )
    # exonic
    cut_site_a = aspl.events.SpliceSite(
        "chr21", 45283507, aspl.events.Strand.MINUS, aspl.events.SpliceSiteType.ACCEPTOR
    )
    # intronic
    cut_site_b = aspl.events.SpliceSite(
        "chr21", 45267585, aspl.events.Strand.MINUS, aspl.events.SpliceSiteType.UNKNOWN
    )
    transcript_cut = transcript.cut(cut_site_a, cut_site_b)
    transcript2_str = "chr21_45267590_45267713_45269839_45270019_45277017_45277142_45278103_45278169_45282349_45282459_45283383_45283507_-"
    
    assert ufmt.format(transcript_cut) == transcript2_str