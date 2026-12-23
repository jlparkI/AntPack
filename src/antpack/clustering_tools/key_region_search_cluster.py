"""Tools for search and clustering on datasets in memory.
For datasets too large to load to memory, consider using the
database tools instead."""
from antpack.antpack_cpp_ext import (
    OnlineSearchClusterCpp, vjgene_parser,
    CDRAlignmentTool)


class KeyRegionSearchClusterTool:


    def __init__(self, cdr3s:list,
        cdr1s:list=[], cdr2s:list=[], vgenes:list=[],
        jgenes:list=[], species:str="human",
        numbering_scheme:str="imgt",
        chain_type:str="heavy",
        cdr_definition:str="imgt",
        prealigned:bool=True):
        """Tool for searching and/or clustering a dataset of
        pre-extracted cdr3s plus any or none of the following:
        cdr1, cd2, vgene, jgene

        You can ask the constructor to align the CDRs you supply,
        or you can supply CDRs you have prealigned yourself using
        the CDR alignment tools. If the latter, the CDRs must
        be IMGT-defined cdrs from the IMGT numbering scheme, or
        Aho-defined cdrs from the Aho numbering scheme.

        Args:
            cdr3s (list): A list of CDR3s -- required.
            cdr1s (list): A list of CDR1s -- optional. If supplied, must
                be same length as list of CDR3s.
            cdr2s (list): A list of CDR2s -- optional. If supplied, must
                be same length as list of CDR3s.
            vgenes (list): A list of vgenes -- optional. If supplied, must
                be same length as list of CDR3s.
            jgenes (list): A list of jgenes -- optional. If supplied, must
                be same length as list of CDR3s.
            species (str): The species with which these sequences are associated.
                Only used if vgenes or jgenes are supplied, otherwise not
                important.
            numbering scheme (str): One of "imgt", "aho", "kabat", "martin".
                Used to align CDRs passed when constructing this tool and/or
                when searching. If CDRs are always passed prealigned this is
                ignored. If CDRs are not prealigned currently only imgt is
                supported.
            chain_type (str): One of "heavy", "light".
            cdr_definition (str): Currently only 'imgt' is supported if sequences
                are not prealigned; otherwise this value is ignored.
            prealigned (bool): If True, the supplied sequences are assumed to
                be prealigned (an error will be thrown if some of them have
                different lengths from others, e.g. if one CDR1 is length 10
                and another is length 12). If False, this object will use
                the specified numbering scheme to align them.
        """
        if len(cdr3s) == 0:
            raise ValueError("No sequences were supplied!")

        self.alignment_tool = None

        if not prealigned:
            self.alignment_tool = CDRAlignmentTool(numbering_scheme,
                    cdr_definition, chain_type)
            cdr3s = self.alignment_tool.align_initial_cdr_list(cdr3s, 3)[1]
            cdr1s = self.alignment_tool.align_initial_cdr_list(cdr1s, 1)[1]
            cdr2s = self.alignment_tool.align_initial_cdr_list(cdr2s, 2)[1]

        cdr1len, cdr2len = 0, 0
        cdr3len = len(cdr3s[0])
        if len(cdr1s) > 0:
            if len(cdr1s) != len(cdr3s):
                raise ValueError("If supplying CDR1s, there must be just as "
                    "many cdr1s as cdr3s.")
            cdr1len = len(cdr1s[0])
        if len(cdr2s) > 0:
            cdr2len = len(cdr2s[0])
            if len(cdr2s) != len(cdr3s):
                raise ValueError("If supplying CDR2s, there must be just as "
                    "many cdr2s as cdr3s.")
        
        if len(vgenes) > 0:
            if len(vgenes) != len(cdr3s):
                raise ValueError("If supplying vgenes, there must be just as "
                    "many vgenes as cdr3s.")
        if len(jgenes) > 0:
            if len(jgenes) != len(cdr3s):
                raise ValueError("If supplying jgenes, there must be just as "
                    "many jgenes as cdr3s.")

        self.internal_search_tool = OnlineSearchClusterCpp(
            len(cdr3s), cdr3len, cdr1len, cdr2len, 0,
            len(vgenes) > 0, len(jgenes) > 0,
            numbering_scheme)

        vgene = (-1, -1, -1)
        jgene = (-1, -1, -1)

        for i, cdr3 in enumerate(cdr3s):
            cdr1, cdr2 = "", ""
            if len(cdr1s) > 0:
                cdr1 = cdr1s[i]
            if len(cdr2s) > 0:
                cdr2 = cdr2s[i]
            if len(vgenes) > 0:
                vgene = vjgene_parser(vgenes[i], species)[0]
                vgene = (vgene[1], vgene[2], vgene[3])
            if len(jgenes) > 0:
                jgene = vjgene_parser(jgenes[i], species)[0]
                jgene = (jgene[1], jgene[2], jgene[3])

            self.internal_search_tool.add_sequence(cdr3, cdr1, cdr2, "", vgene, jgene)
        
        self.numbering_scheme = numbering_scheme


    def search(self, cdr3s:list,
        cdr1s:list=[], cdr2s:list=[], vgenes:list=[],
        jgenes:list=[], species:str="", search_type_code:int=0,
        max_distance:tuple=(0,0,0), pid_cutoff:tuple=(0.,0.,0.),
        max_indels:tuple=(0,0,0), prealigned:bool=False,
        nearest_only:bool=False):
        """Search a list of sequences against the dataset stored by
        this object. Retrieve either the idnumbers for all hits
        or only the idnumber for the closest match.

        Args:
            cdr3s (list): A list of cdr3s to search against the
                stored dataset. Required.
            cdr1s (list): A list of cdr1s to search. Optional. If
                supplied, must be same length as cdr3s, and if the
                stored dataset does not have cdr1s (i.e. this object
                was created without supplying cdr1s), an error will be
                thrown.
            cdr2s (list): A list of cdr2s to search. Optional. If
                supplied, must be same length as cdr3s, and if the
                stored dataset does not have cdr2s, an error will be
                thrown.
            vgenes (list): A list of vgenes to search. Optional. If
                supplied, must be same length as cdr3s, and if the
                stored dataset does not have vgenes, an error will be
                thrown.
            jgenes (list): A list of jgenes to search. Optional. If
                supplied, must be same length as cdr3s, and if the
                stored dataset does not have jgenes, an error will be
                thrown.
            species (str): A species for v and j genes. Optional. Only used
                if vgenes and jgenes are supplied.
            search_type_code (int): One of 0 (Hamming), 1 (BLOSUM),
                2 (percent identity), or 3 (symmetric percent identity).
                For 3, a hit is only a hit if within percent identity
                criteria defined using EITHER the hit or the query.
            max_distance (tuple): The maximum distance on cdr1, cdr2 and
                cdr3 in order. If cdr1s and/or cdr2s are not supplied, those
                specified distances are ignored. This argument is for Hamming
                and BLOSUM distance searches only; for percent identity
                searches, this argument is ignored and pid_cutoff is used
                instead.
            pid_cutoff (tuple): The minimum percent identity on cdr1, cdr2 and
                cdr3 in order. If cdr1s and/or cdr2s are not supplied, those
                specified distances are ignored. This argument is for percent
                identity searches (symmetric or not) only; for Hamming and BLOSUM
                searches, this argument is ignored.
            max_indels (tuple): The maximum number of indels to allow on cdr1,
                cdr2 and cdr3 (in order). If 0, you are requiring that hit
                cdrs have same length as query. If cdr1s and/or cdr2s are not
                supplied, those specified values are ignored.
            prealigned (bool): If True, the sequences are assumed to have the
                same length as those stored when the class was created and if
                not an error is thrown. If False, the sequences will be aligned
                to match the stored ones. If the sequences are longer than anything
                that is stored, this can result in false positives, because extra
                positions not present in the stored dataset will be ignored.
            nearest_only (bool): If True, only the closest hit in each case is
                returned; all others are discarded.

        Returns:
            hits (list): If nearest_only is True, this is a list the same
                length as cdr3s; each entry is the idnumber of the closest
                hit (i.e. the position in the list of cdr3s supplied when class
                was created for the hit). Otherwise this is a list of lists
                where each sublist is the set of hits found for that query that
                satisfied the criteria. To get the distance of a query from
                a hit, use get_distance below.
        """
        internal_cdr3s = cdr3s
        internal_cdr2s = cdr2s
        internal_cdr1s = cdr1s
        if not prealigned:
            if self.alignment_tool is None:
                raise ValueError("To use non-aligned cdrs, the search and "
                                 "cluster tool should have been set up using" \
                                 "nonaligned CDRs originally. You cannot set the" \
                                 "tool up with prealigned cdrs then search with cdrs" \
                                 "that have not been aligned to be same length.")
            internal_cdr3s = self.alignment_tool.align_initial_cdr_list(cdr3s, 3)[1]
            internal_cdr1s = self.alignment_tool.align_initial_cdr_list(cdr1s, 1)[1]
            internal_cdr2s = self.alignment_tool.align_initial_cdr_list(cdr2s, 2)[1]

        internal_vgenes, internal_jgenes = [], []
        for vgene in vgenes:
            vgene_code = vjgene_parser(vgene, species)[0]
            vgene_code = (vgene_code[1], vgene_code[2], vgene_code[3])
            internal_vgenes.append(vgene_code)
        for jgene in jgenes:
            jgene_code = vjgene_parser(jgene, species)[0]
            jgene_code = (jgene_code[1], jgene_code[2], jgene_code[3])
            internal_jgenes.append(jgene_code)

        if nearest_only:
            return self.internal_search_tool.search_sequences_nearest_only(
                                    internal_cdr3s, internal_cdr1s, internal_cdr2s, [],
                                    internal_vgenes, internal_jgenes,
                                    search_type_code, max_distance,
                                    pid_cutoff, max_indels, 1000)
        return self.internal_search_tool.search_sequences(internal_cdr3s,
                        internal_cdr1s, internal_cdr2s, [],
                        internal_vgenes, internal_jgenes,
                        search_type_code, max_distance,
                        pid_cutoff, max_indels, 1000)



    def get_distance(self,
        target_id:int, cdr3:str, cdr1:str="", cdr2:str="",
        search_type_code:int=0, prealigned:bool=False):
        """Calculates the distance between an input cdr3 (and 1 and 2 if relevant)
        and a specified id number (usually a hit from search above).
        
        Args:
            target_id (int): An idnumber referring to one of the sequences stored
                by this class.
            cdr3 (str): A cdr3 to check against the specified target id.
            cdr1 (str): A cdr1 to check against the specified target id. Optional.
                Should only be supplied if cdr1s were supplied when creating this
                class.
            cdr2 (str): A cdr2 to check against the specified target id. Optional.
                Should only be supplied if cdr2s were supplied when creating this
                class.
            search_type_code (int): One of 0 (Hamming), 1 (BLOSUM),
                2 (percent identity), or 3 (symmetric percent identity).
                For 3, a hit is only a hit if within percent identity
                criteria defined using EITHER the hit or the query.
            prealigned (bool): If True, the sequences are assumed to have the
                same length as those stored when the class was created and if
                not an error is thrown. If False, the sequences will be aligned
                to match the stored ones. If the sequences are longer than anything
                that is stored, this can result in false positives, because extra
                positions not present in the stored dataset will be ignored.
        """
        internal_cdr3, internal_cdr2, internal_cdr1 = cdr3, cdr2, cdr1
        if not prealigned:
            if self.alignment_tool is None:
                raise ValueError("To use non-aligned cdrs, the search and "
                                    "cluster tool should have been set up using" \
                                    "nonaligned CDRs originally. You cannot set the" \
                                    "tool up with prealigned cdrs then search with cdrs" \
                                    "that have not been aligned to be same length.")
            internal_cdr3 = self.alignment_tool.align_initial_cdr_list(
                [internal_cdr3], 3)[1][0]
            internal_cdr1 = self.alignment_tool.align_initial_cdr_list(
                [internal_cdr1], 1)[1][0]
            internal_cdr2 = self.alignment_tool.align_initial_cdr_list(
                [internal_cdr2], 2)[1][0]

        return self.internal_search_tool.get_distance(internal_cdr3, internal_cdr2,
                                                      internal_cdr1, search_type_code,
                                                      target_id)


    def dbscan_cluster(self, search_type_code:int=0,
        max_distance:tuple=(0,0,0), pid_cutoff:tuple=(0.,0.,0.),
        max_indels:tuple=(0,0,0), min_pts:int=2,
        assign_noise_to_clusters:bool=True):
        """Clusters all sequences that were stored when the class was created
        using the DBSCAN algorithm.
        
        search_type_code (int): One of 0 (Hamming), 1 (BLOSUM),
            2 (percent identity), or 3 (symmetric percent identity).
            For 3, a hit is only a hit if within percent identity
            criteria defined using EITHER the hit or the query.
        max_distance (tuple): The maximum distance on cdr1, cdr2 and
            cdr3 in order. If cdr1s and/or cdr2s were not supplied, those
            specified distances are ignored. This argument is for Hamming
            and BLOSUM distance searches only; for percent identity
            searches, this argument is ignored and pid_cutoff is used
            instead.
        pid_cutoff (tuple): The minimum percent identity on cdr1, cdr2 and
            cdr3 in order. If cdr1s and/or cdr2s were not supplied, those
            specified distances are ignored. This argument is for percent
            identity searches (symmetric or not) only; for Hamming and BLOSUM
            searches, this argument is ignored.
        max_indels (tuple): The maximum number of indels to allow on cdr1,
            cdr2 and cdr3 (in order). If 0, you are requiring that hit
            cdrs have same length as query. If cdr1s and/or cdr2s were not
            supplied, those specified values are ignored.
        min_pts (int): The minimum number of neighbors (including itself)
            for a sequence to be a cluster center. This is an extremely
            important parameter for DBSCAN. If set to 2, the end result
            is essentially single linkage clustering.
        assign_noise_to_clusters (bool): If True, each noise point (i.e. with <
            min_pts) is assigned its own unique cluster number. If False, all noise
            points are assigned default cluster number -1.
        """
        return self.internal_search_tool.dbscan_clustering(
            search_type_code, max_distance, pid_cutoff, max_indels,
            min_pts, assign_noise_to_clusters)