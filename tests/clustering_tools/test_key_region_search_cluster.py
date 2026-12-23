"""Test the KeyReegionSearchClusterTool for reliability."""
import os
import pandas as pd
from antpack.clustering_tools.key_region_search_cluster import (
    KeyRegionSearchClusterTool)
from antpack import SingleChainAnnotator, VJGeneTool
from ..conftest import (get_test_data_filepath)




def test_search_capabilities(get_test_data_filepath):
    """Check that searches on CDRs retrieve the sequences that
    we would expect based on a brute-force exact search
    previously saved to file."""
    test_filepath = get_test_data_filepath
    raw_data = pd.read_csv(os.path.join(test_filepath,
                        "prepped_search_cluster_test.csv.gz"))

    # These are the settings originally used to generate the search test results.
    # Note that for this test since it doesn't really matter (we just want to check
    # ability to search CDRs) we use heavy chains only. The first two settings are
    # numbering scheme and heavy chain CDR scheme, so the third setting which is light
    # chain CDR scheme is irrelevant but included for clarity.
    for scheme_settings in [("imgt", "north", "imgt"),
        ("kabat", "imgt", "kabat"), ("martin", "martin", "aho"),
        ("aho", "north", "aho")]:
        matching_settings = '_'.join(scheme_settings)
        valid_query = [r==matching_settings for r in
                       raw_data.search_schemes.tolist()]
        sca = SingleChainAnnotator(scheme=scheme_settings[0], chains=["H"])
        vjt = VJGeneTool(scheme=scheme_settings[0])
        annotations = sca.analyze_seqs(raw_data.VHorVHH.tolist())
        codes, msa = sca.build_msa(raw_data.VHorVHH.tolist(), annotations)
        cdr_labels = sca.assign_cdr_labels(codes, "H", scheme_settings[1])

        cdr3_start = cdr_labels.index('cdr3')
        cdr3_end = cdr_labels.index('fmwk4')
        cdr3s = [m[cdr3_start:cdr3_end] for m in msa]

        cdr2_start = cdr_labels.index('cdr2')
        cdr2_end = cdr_labels.index('fmwk3')
        cdr2s = [m[cdr2_start:cdr2_end] for m in msa]

        cdr1_start = cdr_labels.index('cdr1')
        cdr1_end = cdr_labels.index('fmwk2')
        cdr1s = [m[cdr1_start:cdr1_end] for m in msa]

        vgenes, jgenes, species_codes = [], [], []
        for seq, annotation in zip(raw_data.VHorVHH.tolist(), annotations):
            vgene, jgene, _, _, species = vjt.assign_vj_genes(annotation, seq,
                                                              "human", "identity")
            vgenes.append(vgene)
            jgenes.append(jgene)
            species_codes.append(species)

        KRT = KeyRegionSearchClusterTool(cdr3s, cdr1s, cdr2s, vgenes, jgenes,
                                         "human", scheme_settings[0], "heavy",
                                         scheme_settings[1], True)


        # For reference, for all cdr search, the search settings are
        # ["search_type", "cdr_cutoff", "cdr3_hamming_cutoff",
        # "cdr12_hamming_cutoff", "cdr3_blosum_cutoff", "cdr12_blosum_cutoff",
        # "search_mode", "cdr_length_shift", "symmetric_search",
        # "use_vgene_family_only", "use_vgene", "use_jgene"]

        ctr = 0
        for cdr3, cdr1, cdr2, vgene, jgene, \
                search_setting_str, gt_result_str, use_as_query in zip(
                cdr3s, cdr1s, cdr2s, vgenes, jgenes,
                raw_data.heavy_search_settings.tolist(),
                raw_data.heavy_search_results.tolist(),
                valid_query):
            if not use_as_query:
                continue
            search_setting = search_setting_str.split("_")
            # For now skip use vgene family only since KRT does not support this.
            if search_setting[9] == "True":
                continue
            # For now skip search mode '3' only.
            if search_setting[6] == '3':
                continue
            gt_result = [tuple(int(float(gval)) for gval in g.split('*')[:2]) for g in
                         gt_result_str.split('_')]

            pid_cutoff = float(search_setting[1])
            max_indels = int(search_setting[7])

            if search_setting[0] == "hamming":
                search_code = 0
                max_distance = int(search_setting[2])
                max_cdr12_distance = int(search_setting[3])
            elif search_setting[0] == "blosum":
                search_code = 1
                max_distance = int(search_setting[4])
                max_cdr12_distance = int(search_setting[5])
            else:
                continue
                max_distance=0
                max_cdr12_distance = 0
                search_code = 2
                if search_setting[8] == 'True':
                    search_code = 3

            vgene_query, jgene_query = [], []
            if search_setting[10] == "True":
                vgene_query = [vgene]
            if search_setting[11] == "True":
                jgene_query = [jgene]

            if search_setting[6] == '3':
                hit_idx = KRT.search([cdr3], [], [], vgene_query, jgene_query,
                                "human", search_code,
                                (max_cdr12_distance, max_cdr12_distance, max_distance),
                                (pid_cutoff, pid_cutoff, pid_cutoff),
                                (1000, 1000, max_indels),
                                True, False)[0]
            else:
                hit_idx = KRT.search([cdr3], [cdr1], [cdr2], vgene_query, jgene_query,
                                "human", search_code,
                                (max_cdr12_distance, max_cdr12_distance, max_distance),
                                (pid_cutoff, pid_cutoff, pid_cutoff),
                                (1000, 1000, max_indels),
                                True, False)[0]
            hit_data = [(hidx, KRT.get_distance(hidx, cdr3, cdr1, cdr2,
                            search_code, True)) for hidx in hit_idx]
            hit_data = sorted(hit_data)
            gt_result = sorted(gt_result)
            if hit_data != gt_result:
                import pdb
                pdb.set_trace()
            assert hit_data==gt_result
            ctr += 1
        import pdb
        pdb.set_trace()