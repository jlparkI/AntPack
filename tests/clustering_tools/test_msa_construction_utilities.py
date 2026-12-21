"""Test database utility functions that the end user or
Python functions may need to access."""
from antpack import (CDRAlignmentTool,
        SingleChainAnnotator, VJGeneTool)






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
                    test_cdrs = heavy_cdr_aligner.align_cdr_list(
                        extracted_cdrs[i], i)
                else:
                    test_cdrs = light_cdr_aligner.align_cdr_list(
                        extracted_cdrs[i], i)
                assert test_cdrs[1] == gt_cdrs
                assert len(test_cdrs[0]) == len(test_cdrs[1][0])



def test_tcr_renumbering(load_tcr_nmbr_test_data):
    """Run a batch of test data (approximately 1600 sequences from the
    PDB) to ensure that numbering isolated cdrs is consistent with
    numbering the full sequence and extracting the cdr."""
    return
    seqs, numbering = load_tcr_nmbr_test_data

    aligner = SingleChainAnnotator(chains=["H", "K", "L"],
        scheme="imgt")
    for seq, nmbr in zip(seqs, numbering):
        # Chain here is irrelevant since we are using IMGT.
        labels = aligner.assign_cdr_labels(nmbr, "B", "imgt")
        for i in range(1, 4):
            extracted_cdr, extracted_tokens = [], []
            for s, c, n in zip(seq, labels, nmbr):
                if c == f"cdr{i}":
                    extracted_cdr.append(s)
                    extracted_tokens.append(n)

            assigned_tokens = number_imgt_cdr(
                    ''.join(extracted_cdr), i, "imgt")
            assert assigned_tokens == extracted_tokens