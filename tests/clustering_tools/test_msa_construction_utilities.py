"""Test database utility functions that the end user or
Python functions may need to access."""
from antpack import (CDRAlignmentTool,
        SingleChainAnnotator, VJGeneTool)






def test_mab_renumbering(load_mab_nmbr_test_data):
    """Run a batch of test data (approximately 1600 sequences from the
    PDB) to ensure that numbering isolated cdrs is consistent with
    numbering the full sequence and extracting the cdr."""
    seqs, _ = load_mab_nmbr_test_data

    for scheme in ['imgt', 'aho']:
        aligner = SingleChainAnnotator(chains=["H", "K", "L"],
            scheme=scheme)

        for cdr_definition in ["imgt", "aho", "north", "kabat", "martin"]:
            heavy_cdr_aligner = CDRAlignmentTool(
                scheme, cdr_definition, "heavy")
            light_cdr_aligner = CDRAlignmentTool(
                scheme, cdr_definition, "light")

            annotations = aligner.analyze_seqs(seqs)

            for seq, annotation in zip(seqs, annotations):
                if annotation[1] < 0.8 or annotation[3] != "":
                    continue
                # Chain here is irrelevant since we are using IMGT.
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
                    if assigned_tokens != extracted_tokens:
                        import pdb
                        pdb.set_trace()
                    assert assigned_tokens == extracted_tokens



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