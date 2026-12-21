"""Test database utility functions that the end user or
Python functions may need to access."""
from antpack import (SingleChainAnnotator)
from antpack.antpack_cpp_ext import (CDRAlignmentTool)






def test_mab_renumbering(load_mab_nmbr_test_data):
    """Run a batch of test data (approximately 1600 sequences from the
    PDB) to ensure that numbering isolated cdrs is consistent with
    numbering the full sequence and extracting the cdr."""
    seqs, _ = load_mab_nmbr_test_data

    for scheme in ['imgt']:
        aligner = SingleChainAnnotator(chains=["H", "K", "L"],
            scheme=scheme)

        cdr_definition = scheme
        heavy_cdr_aligner = CDRAlignmentTool(
            scheme, cdr_definition, "heavy")
        light_cdr_aligner = CDRAlignmentTool(
            scheme, cdr_definition, "light")

        annotations = aligner.analyze_seqs(seqs)

        for selected_chain_type in ("H", "L"):
            extracted_cdrs = {k:[] for k in range(1,4)}
            retained_annotations, retained_seqs = [], []

            for seq, annotation in zip(seqs, annotations):
                if annotation[2] != selected_chain_type:
                    if selected_chain_type == "H" or annotation[2] == "H":
                        continue
                if annotation[1] < 0.8 or annotation[3] != "":
                    continue
                
                retained_seqs.append(seq)
                retained_annotations.append(annotation)
                labels = aligner.assign_cdr_labels(
                    annotation[0], "H", cdr_definition)

                for i in range(1, 4):
                    extracted_cdr, extracted_tokens = [], []
                    for s, c, n in zip(seq, labels, annotation[0]):
                        if c == f"cdr{i}":
                            extracted_cdr.append(s)
                            extracted_tokens.append(n)

                    if annotation[2] == 'H':
                        assigned_tokens = heavy_cdr_aligner.number_cdr(
                            ''.join(extracted_cdr), i)
                    else:
                        assigned_tokens = light_cdr_aligner.number_cdr(
                            ''.join(extracted_cdr), i)
                    assert assigned_tokens == extracted_tokens
                    extracted_cdrs[i].append(''.join(extracted_cdr))

            codes, msa = aligner.build_msa(retained_seqs, retained_annotations)
            labels = aligner.assign_cdr_labels(codes,
                    selected_chain_type, "imgt")
            for i in range(1, 4):
                gt_cdrs = [''.join([letter for (letter, label) in
                            zip(seq, labels) if label.startswith(f'cdr{i}')]) for seq in msa]
                if selected_chain_type == "H":
                    test_cdrs = heavy_cdr_aligner.align_initial_cdr_list(
                        extracted_cdrs[i], i)
                else:
                    test_cdrs = light_cdr_aligner.align_initial_cdr_list(
                        extracted_cdrs[i], i)
                assert test_cdrs[1] == gt_cdrs
                assert len(test_cdrs[0]) == len(test_cdrs[1][0])

                # Test that subsequent numbering gives the same results.
                if selected_chain_type == "H":
                    retest_cdrs = heavy_cdr_aligner.align_subsequent_cdr_list(
                        extracted_cdrs[i], i)
                else:
                    retest_cdrs = light_cdr_aligner.align_subsequent_cdr_list(
                        extracted_cdrs[i], i)
                assert retest_cdrs[1] == test_cdrs[1]
                assert retest_cdrs[0] == test_cdrs[0]



def test_tcr_renumbering(load_tcr_nmbr_test_data):
    """Run a batch of test data (approximately 1600 sequences from the
    PDB) to ensure that numbering isolated cdrs is consistent with
    numbering the full sequence and extracting the cdr."""
    seqs, numbering = load_tcr_nmbr_test_data

    aligner = SingleChainAnnotator(chains=["H", "K", "L"],
        scheme="imgt")
    # Chain doesn't matter here since we are performing numbering only
    # for imgt only.
    cdr_aligner = CDRAlignmentTool(
                "imgt", "imgt", "heavy")

    for seq, nmbr in zip(seqs, numbering):
        # Chain here is irrelevant since we are using IMGT.
        labels = aligner.assign_cdr_labels(nmbr, "B", "imgt")
        for i in range(1, 4):
            extracted_cdr, extracted_tokens = [], []
            for s, c, n in zip(seq, labels, nmbr):
                if c == f"cdr{i}":
                    extracted_cdr.append(s)
                    extracted_tokens.append(n)

            assigned_tokens = cdr_aligner.number_cdr(
                    ''.join(extracted_cdr), i)
            assert assigned_tokens == extracted_tokens


def test_possible_error_modes(load_mab_nmbr_test_data):
    """Check possible error modes."""
    seqs, _ = load_mab_nmbr_test_data
    cdr_aligner = CDRAlignmentTool(
        "imgt", "imgt", "heavy")

    init_seqs = []
    tokens, msa = cdr_aligner.align_initial_cdr_list(init_seqs, 1)
    assert tokens == []
    assert msa == []
    assert cdr_aligner.align_subsequent_cdr_list(init_seqs, 1)[1] == []
    assert cdr_aligner.align_subsequent_cdr_list(init_seqs, 2)[1] == []
    assert cdr_aligner.align_subsequent_cdr_list(seqs, 1)[1] == [''] * len(seqs)
    assert cdr_aligner.align_subsequent_cdr_list(seqs, 3)[1] == [''] * len(seqs)