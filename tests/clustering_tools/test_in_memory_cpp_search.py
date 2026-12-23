"""Test in memory search tools for accuracy."""
import os
import pytest
import pandas as pd
from antpack.antpack_cpp_ext import CDRTrieCpp
from antpack import SingleChainAnnotator
from ..conftest import (get_test_data_filepath)


def test_for_errors(get_test_data_filepath):
    """Check that the CDRTrieCpp behaves correctly when confronted with
    invalid inputs."""
    test_filepath = get_test_data_filepath
    raw_data = pd.read_csv(os.path.join(test_filepath,
                        "prepped_search_cluster_test.csv.gz"))
    with pytest.raises(RuntimeError):
        cpp_trie = CDRTrieCpp(0, 10, "imgt")
    with pytest.raises(RuntimeError):
        cpp_trie = CDRTrieCpp(1000, -1, "imgt")
    with pytest.raises(RuntimeError):
        cpp_trie = CDRTrieCpp(1000, 10, "elephant")

    cpp_trie = CDRTrieCpp(raw_data.shape[0], len(raw_data.VHorVHH.values[0]), "imgt")
    assert cpp_trie.add_sequence("") == 1
    assert cpp_trie.add_sequence(raw_data.VHorVHH.values[0].replace('A', '*')) == 1
    with pytest.raises(RuntimeError):
        cpp_trie.search_sequence(raw_data.VHorVHH.values[0], 0, 4, 0.8, 1)
    with pytest.raises(RuntimeError):
        cpp_trie.search_sequences(raw_data.VHorVHH.values[:2], 0, 4, 0.8, 1)


def test_in_memory_basic_search(get_test_data_filepath):
    """Check that searches on CDRs retrieve the sequences that
    we would expect based on a brute-force exact search."""
    test_filepath = get_test_data_filepath
    raw_data = pd.read_csv(os.path.join(test_filepath,
                        "prepped_search_cluster_test.csv.gz"))

    # These are the settings originally used to generate the search test results.
    # Note that for this test since it doesn't really matter (we just want to check
    # ability to search CDRs) we use heavy chains only. The first two settings are
    # numbering scheme and heavy chain CDR scheme, so the third setting is irrelevant
    # but listed anyway for clarity.
    for scheme_settings in [("imgt", "north", "imgt"),
        ("kabat", "imgt", "kabat"), ("martin", "martin", "aho"),
        ("aho", "north", "aho")]:
        matching_settings = '_'.join(scheme_settings)
        valid_query = [r==matching_settings for r in
                       raw_data.cdr3_only_search_schemes.tolist()]
        sca = SingleChainAnnotator(scheme=scheme_settings[0], chains=["H"])
        annotations = sca.analyze_seqs(raw_data.VHorVHH.tolist())
        codes, msa = sca.build_msa(raw_data.VHorVHH.tolist(), annotations)
        cdr_labels = sca.assign_cdr_labels(codes, "H", scheme_settings[1])
        cdr3_start = cdr_labels.index('cdr3')
        cdr3_end = cdr_labels.index('fmwk4')
        seqs = [m[cdr3_start:cdr3_end] for m in msa]

        cpp_trie = CDRTrieCpp(len(seqs), len(seqs[0]), scheme_settings[0])
        for seq in seqs:
            cpp_trie.add_sequence(seq)

        # For reference, for CDR3 only search, the search settings are
        # ["search_type", "cdr_cutoff", "cdr3_hamming_cutoff",
        # "cdr12_hamming_cutoff", "cdr3_blosum_cutoff", "cdr12_blosum_cutoff",
        # "search_mode", "cdr_length_shift", "symmetric_search"]

        ctr = 0
        for seq, search_setting_str, gt_result_str, use_as_query in zip(
                seqs, raw_data.heavy_cdr3_only_search_settings.tolist(),
                raw_data.heavy_cdr3_only_search_results.tolist(),
                valid_query):
            if not use_as_query:
                continue
            search_setting = search_setting_str.split("_")
            gt_result = [tuple(int(float(gval)) for gval in g.split('*')[:2]) for g in
                         gt_result_str.split('_')]

            pid_cutoff = float(search_setting[1])
            max_indels = int(search_setting[7])

            if search_setting[0] == "hamming":
                search_code = 0
                max_distance = int(search_setting[2])
            elif search_setting[0] == "blosum":
                search_code = 1
                max_distance = int(search_setting[4])
            else:
                max_distance=0
                search_code = 2
                if search_setting[8] == 'True':
                    search_code = 3

            hit_idx = cpp_trie.search_sequence(seq, search_code,
                            max_distance, pid_cutoff, max_indels)
            hit_data = [(hidx, cpp_trie.get_distance(seq, search_code, hidx))
                        for hidx in hit_idx]
            hit_data = sorted(hit_data)
            gt_result = sorted(gt_result)
            assert hit_data==gt_result
            ctr += 1