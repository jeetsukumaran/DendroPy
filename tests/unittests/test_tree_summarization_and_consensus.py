#! /usr/bin/env python
# -*- coding: utf-8 -*-

##############################################################################
##  DendroPy Phylogenetic Computing Library.
##
##  Copyright 2010-2026 Jeet Sukumaran, Mark T. Holder, and Matthew Andres Moreno.
##  All rights reserved.
##
##  See "LICENSE.rst" for terms and conditions of usage.
##
##  If you use this work or any portion thereof in published work,
##  please cite it as:
##
##     Moreno, M. A., Holder, M. T., & Sukumaran, J. (2024). DendroPy 5: a
##     mature Python library for phylogenetic computing. Journal of Open
##     Source Software, 9(101), 6943, https://doi.org/10.21105/joss.06943
##
##############################################################################

"""
Tests of summarization.
"""

import collections
import unittest
import warnings
import dendropy
import random
import itertools
from dendropy.calculate import treecompare
from dendropy.calculate import statistics
from dendropy.calculate import treesum
import os
import sys
sys.path.insert(0, os.path.dirname(__file__))
from support import pathmap
from support import dendropytest

class TestConsensusMissingEdgeLengths(unittest.TestCase):

    def _summarize(self, root_lengths, missing_tip=False, include_edge_lengths=True,
            expect_warning=False):
        namespace = dendropy.TaxonNamespace()
        distribution = dendropy.SplitDistribution(taxon_namespace=namespace)
        for index, root_length in enumerate(root_lengths):
            root = "" if root_length is None else ":{}".format(root_length)
            tip = "" if missing_tip and index == 0 else ":{}".format(index + 1)
            tree = dendropy.Tree.get(
                    data="[&R] (A{},(B:{},C:{}):{}){};".format(
                        tip, index + 2, index + 3, index + 4, root),
                    schema="newick", taxon_namespace=namespace)
            distribution.count_splits_on_tree(tree)
        before = {split: list(lengths) for split, lengths in distribution.split_edge_lengths.items()}
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", UserWarning)
            result = treesum.TreeSummarizer().tree_from_splits(
                    distribution, include_edge_lengths=include_edge_lengths)
        if expect_warning:
            self.assertEqual(len(caught), 1)
            self.assertIs(caught[0].category, UserWarning)
            self.assertIn("mix numeric and missing lengths (None)", str(caught[0].message))
            self.assertEqual(caught[0].filename, __file__)
        else:
            self.assertEqual(caught, [])
        self.assertEqual(distribution.split_edge_lengths, before)
        return result

    def test_omitted_root_lengths_stay_undefined(self):
        # No sample has a root length, so there is nothing to warn about.
        result = self._summarize([None, None])
        self.assertIsNone(result.seed_node.edge.length)
        self.assertAlmostEqual(result.find_node_with_taxon_label("A").edge.length, 1.5)

    def test_partly_omitted_root_lengths_warn(self):
        result = self._summarize([1.0, None], expect_warning=True)
        self.assertIsNone(result.seed_node.edge.length)
        self.assertAlmostEqual(result.find_node_with_taxon_label("A").edge.length, 1.5)

    def test_incomplete_edge_sample_stays_undefined(self):
        result = self._summarize([0.0, None], missing_tip=True, expect_warning=True)
        self.assertIsNone(result.seed_node.edge.length)
        self.assertIsNone(result.find_node_with_taxon_label("A").edge.length)
        self.assertAlmostEqual(result.find_node_with_taxon_label("B").edge.length, 2.5)

    def test_defined_zero_and_negative_lengths_are_kept(self):
        for lengths, expected in [([0.0, 0.0], 0.0), ([-2.0, 4.0], 1.0), ([3.0], 3.0)]:
            with self.subTest(lengths=lengths):
                result = self._summarize(lengths)
                self.assertEqual(result.seed_node.edge.length, expected)

    def test_support_only_consensus_with_missing_lengths(self):
        result = self._summarize([None, None], include_edge_lengths=False)
        for node in result:
            self.assertIsNone(node.edge.length)
            self.assertEqual(node.label, "1.0000")

    def test_missing_lengths_on_excluded_splits_do_not_warn(self):
        trees = dendropy.TreeList.get(
                data="[&R] ((A:1,B:1):1,C:1):0;\n"
                     "[&R] ((A:1,C:1),B:1):0;",
                schema="newick")
        distribution = dendropy.SplitDistribution(taxon_namespace=trees.taxon_namespace)
        for tree in trees:
            distribution.count_splits_on_tree(tree)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", UserWarning)
            result = treesum.TreeSummarizer().tree_from_splits(distribution, min_freq=1.0)
        self.assertEqual(caught, [])
        self.assertEqual(result.seed_node.num_child_nodes(), 3)
        self.assertTrue(all(node.edge.length is not None for node in result))

class TestConsensusTree(unittest.TestCase):

    def setUp(self):
        self.tree_list = dendropy.TreeList()
        for t in range(1, 5):
            tf = pathmap.tree_source_path('pythonidae.mb.run%d.t' % t)
            self.tree_list.read_from_path(tf,
                    'nexus',
                    collection_offset=0,
                    tree_offset=25)
        self.mb_con_tree = dendropy.Tree.get_from_path(
                pathmap.tree_source_path("pythonidae.mb.con"),
                schema="nexus",
                taxon_namespace=self.tree_list.taxon_namespace)
        self.mb_con_tree.encode_bipartitions()

    def testConsensus(self):
        con_tree = self.tree_list.consensus(
                min_freq=0.50,
                is_bipartitions_updated=False,
                support_label_decimals=2)
        con_tree.encode_bipartitions()
        self.assertEqual(treecompare.symmetric_difference(self.mb_con_tree, con_tree), 0)
        self.assertEqual(len(con_tree.bipartition_encoding), len(self.mb_con_tree.bipartition_encoding))
        for bipartition in self.mb_con_tree.bipartition_encoding:
            edge1 = self.mb_con_tree.bipartition_edge_map[bipartition]
            edge2 = con_tree.bipartition_edge_map[bipartition]
            if edge1.head_node.label and edge2.head_node.label:
                s1 = float(edge1.head_node.label)
                s2 = round(float(edge2.head_node.label), 2)
                self.assertAlmostEqual(s1, s2, 2)

class TestBasicCredibilityScoring(unittest.TestCase):

    def get_trees(self):
        trees = dendropy.TreeList.get_from_path(
                pathmap.tree_source_path("issue_mth_2009-02-03.rooted.nexus"),
                "nexus")
        return trees

    def setUp(self):
        self.trees = self.get_trees()

    def test_product_of_credibilities(self):
        ta = self.trees.as_tree_array(is_rooted_trees=True)
        sd = self.get_trees().split_distribution(is_bipartitions_updated=False) # for independent verification
        scores, max_idx = ta.calculate_log_product_of_split_supports()
        self.assertEqual(len(scores), len(self.trees))
        for score, tree in zip(scores, self.trees):
            self.assertAlmostEqual(score, sd.log_product_of_split_support_on_tree(tree))
        self.assertEqual(max_idx, 70)
        self.assertAlmostEqual(scores[max_idx], -33.888380488585284)
        t0 = self.trees[70]
        t1 = ta.maximum_product_of_split_support_tree()
        self.assertEqual(treecompare.symmetric_difference(t0, t1), 0)

    def test_sum_of_credibilities(self):
        ta = self.trees.as_tree_array(is_rooted_trees=True)
        sd = self.get_trees().split_distribution(is_bipartitions_updated=False) # for independent verification
        scores, max_idx = ta.calculate_sum_of_split_supports()
        self.assertEqual(len(scores), len(self.trees))
        for score, tree in zip(scores, self.trees):
            self.assertAlmostEqual(score, sd.sum_of_split_support_on_tree(tree))
        self.assertEqual(max_idx, 73)
        self.assertAlmostEqual(scores[max_idx], 30.89)
        t0 = self.trees[73]
        t1 = ta.maximum_sum_of_split_support_tree()
        self.assertEqual(treecompare.symmetric_difference(t0, t1), 0)

    def test_split_distribution_max_sum_of_credibilities(self):
        sd = self.trees.split_distribution(is_bipartitions_updated=False)
        t0 = self.trees[73]
        score = sd.sum_of_split_support_on_tree(t0)
        self.assertAlmostEqual(score, 30.89)

        # # Best tree: bootrep74 (tree number 74)
        # # Highest Sum Clade Credibility: 30.89
        # # Best tree: bootrep74 (tree number 74)
        # # Highest Sum Clade Credibility: 31.185714285714287

        # scores, max_idx = ta.calculate_log_product_of_split_supports()
        # self.assertEqual(len(scores), len(self.trees))
        # self.assertEqual(max_idx, 70)
        # t1 = ta.maximum_product_of_split_support_tree()
        # self.assertEqual(treecompare.symmetric_difference(t0, t1), 0)
        # t1, t2 = tsum.calculate_tree_clade_credibilities(trees=trees)
        # for t in trees:
        #     self.assertTrue(hasattr(t, "log_product_of_split_support"))
        #     self.assertTrue(hasattr(t, "sum_of_split_posteriors"))
        # self.assertEqual(trees.index(t1), 70)
        # self.assertAlmostEqual(t1.log_product_of_split_support, -33.888380488585284)
        # # self.assertAlmostEqual(t1.sum_of_split_posteriors, 85.83000000000001)

    # def test_from_trees_noburnin_max_sum_cc(self):
        # trees = dendropy.TreeList.get_from_path(
        #         pathmap.tree_source_path("issue_mth_2009-02-03.rooted.nexus"),
        #         "nexus")
        # tsum = treesum.TreeSummarizer()
        # t1, t2 = tsum.calculate_tree_clade_credibilities(trees=trees)
        # for t in trees:
        #     self.assertTrue(hasattr(t, "log_product_of_split_support"))
        #     self.assertTrue(hasattr(t, "sum_of_split_posteriors"))
        # self.assertEqual(trees.index(t2), 73)
        # # self.assertAlmostEqual(t2.log_product_of_split_support, -38.45253940270466)
        # self.assertAlmostEqual(t2.sum_of_split_posteriors, 89.89000000000001)

    # def test_from_trees_with_burnin_max_product_cc(self):
        # trees = dendropy.TreeList.get_from_path(
        #         pathmap.tree_source_path("issue_mth_2009-02-03.rooted.nexus"),
        #         "nexus")
        # burnin = 30
        # tsum = treesum.TreeSummarizer()
        # t1, t2 = tsum.calculate_tree_clade_credibilities(
        #         trees=trees,
        #         burnin=burnin)
        # for t in trees[burnin:]:
        #     self.assertTrue(hasattr(t, "log_product_of_split_support"))
        #     self.assertTrue(hasattr(t, "sum_of_split_posteriors"))

        # # Best tree: bootrep71 (tree number 71)
        # # Highest Log Clade Credibility: -33.95771606695942
        # self.assertEqual(trees.index(t1), 70)
        # self.assertAlmostEqual(t1.log_product_of_split_support, -33.95771606695942)
        # # self.assertAlmostEqual(t1.sum_of_split_posteriors, 85.98571428571427)

    # def test_from_trees_with_burnin_max_sum_cc(self):
        # trees = dendropy.TreeList.get_from_path(
        #         pathmap.tree_source_path("issue_mth_2009-02-03.rooted.nexus"),
        #         "nexus")
        # burnin = 30
        # tsum = treesum.TreeSummarizer()
        # t1, t2 = tsum.calculate_tree_clade_credibilities(
        #         trees=trees,
        #         burnin=burnin)
        # for t in trees[burnin:]:
        #     self.assertTrue(hasattr(t, "log_product_of_split_support"))
        #     self.assertTrue(hasattr(t, "sum_of_split_posteriors"))

        # # Best tree: bootrep74 (tree number 74)
        # # Highest Sum Clade Credibility: 30.89
        # # Best tree: bootrep74 (tree number 74)
        # # Highest Sum Clade Credibility: 31.185714285714287
        # self.assertTrue(trees.index(t2), 73)
        # # self.assertAlmostEqual(t2.log_product_of_split_support, -37.912350577390605)
        # self.assertAlmostEqual(t2.sum_of_split_posteriors, 31.185714285714287)

class TestTreeEdgeSummarization(unittest.TestCase):

    def setUp(self):
        self.support_trees_path = pathmap.tree_source_path("primates.beast.mcmc.trees")
        self.target_tree_path = pathmap.tree_source_path("primates.beast.mcct.noedgelens.tree")
        self.expected_tree_path = pathmap.tree_source_path("primates.beast.mcct.medianh.tre")
        self.burnin = 40

    def testMeanNodeAgeSummarizationOnMCCT(self):
        tree_array = dendropy.TreeArray(ignore_node_ages=False)
        tree_array.read_from_path(
                self.support_trees_path,
                "nexus",
                # colleciton_offset=0,
                tree_offset=self.burnin,
                )
        target_tree = dendropy.Tree.get_from_path(
                self.target_tree_path,
                schema="nexus",
                taxon_namespace=tree_array.taxon_namespace,
                )
        tree_array.summarize_splits_on_tree(
                tree=target_tree,
                is_bipartitions_updated=False,
                set_edge_lengths="median-age",
                )
        expected_tree = dendropy.Tree.get_from_path(
                self.expected_tree_path,
                "nexus",
                taxon_namespace=tree_array.taxon_namespace)
        expected_tree.encode_bipartitions()
        expected_tree.calc_node_ages()
        self.assertEqual(expected_tree.bipartition_encoding, target_tree.bipartition_encoding)
        for exp_bipartition in expected_tree.bipartition_encoding:
            exp_edge = expected_tree.bipartition_edge_map[exp_bipartition]
            obs_edge = target_tree.bipartition_edge_map[exp_bipartition]
            self.assertAlmostEqual(obs_edge.head_node.age, exp_edge.head_node.age)

class TestSummarizeNodeAgesOnTree(unittest.TestCase):
    """
    Regression tests for TreeSummarizer.summarize_node_ages_on_tree().
    """

    def setUp(self):
        self.taxon_namespace = dendropy.TaxonNamespace(["A", "B", "C"])
        support_newicks = [
            "(A:1,(B:1,C:1):1):0;",
            "(A:2,(B:1,C:2):1):0;",
            "(A:1,(B:2,C:1):2):0;",
        ]
        self.support_trees = dendropy.TreeList(taxon_namespace=self.taxon_namespace)
        for newick in support_newicks:
            tree = dendropy.Tree.get(
                    data=newick,
                    schema="newick",
                    taxon_namespace=self.taxon_namespace)
            tree.encode_bipartitions()
            self.support_trees.append(tree)
        self.split_distribution = dendropy.SplitDistribution(
                taxon_namespace=self.taxon_namespace)
        for tree in self.support_trees:
            self.split_distribution.count_splits_on_tree(tree)

    def _get_target_tree(self):
        target_tree = dendropy.Tree.get(
                data="(A:1,(B:1,C:1):1):0;",
                schema="newick",
                taxon_namespace=self.taxon_namespace)
        target_tree.encode_bipartitions()
        return target_tree

    def test_collapse_negative_edges_does_not_crash(self):
        # 'collapse_negative_edges=True' used to compare a not-yet-visited
        # child's 'age' (still None, since ages are assigned in preorder)
        # against its parent's, raising a TypeError.
        target_tree = self._get_target_tree()
        summarizer = treesum.TreeSummarizer()
        result_tree = summarizer.summarize_node_ages_on_tree(
                tree=target_tree,
                split_distribution=self.split_distribution,
                set_edge_lengths=True,
                collapse_negative_edges=True,
                is_bipartitions_updated=True,
                )
        for nd in result_tree.preorder_node_iter():
            if nd.parent_node is not None:
                self.assertGreaterEqual(nd.parent_node.age, nd.age)

    def test_collapse_negative_edges_raises_parent_to_oldest_child(self):
        # 'collapse_negative_edges=True' must actually *collapse* negative
        # edges, not merely avoid crashing: when the summarized age of an
        # internal node comes out older than its parent's summarized age
        # (a negative edge), the parent's age is raised to its oldest
        # child's age. Here the (B,C) split is summarized deep while the
        # root split is summarized shallow, so without collapsing the root
        # ends up younger than its (B,C) child.
        support_newicks = [
            "((A:0.1,B:0.1):0.1,C:0.2);",   # topology ((A,B),C); root age 0.2, no (B,C) split
            "((A:0.1,B:0.1):0.1,C:0.2);",   # again, to keep the root/full-split age shallow
            "(A:1.0,(B:0.9,C:0.9):0.1);",   # topology (A,(B,C)); (B,C) split age 0.9
        ]
        split_distribution = dendropy.SplitDistribution(
                taxon_namespace=self.taxon_namespace,
                ignore_node_ages=False)
        for newick in support_newicks:
            tree = dendropy.Tree.get(
                    data=newick,
                    schema="newick",
                    taxon_namespace=self.taxon_namespace,
                    rooting="force-rooted")
            tree.encode_bipartitions()
            tree.calc_node_ages()
            split_distribution.count_splits_on_tree(
                    tree, is_bipartitions_updated=True)

        def summarize(collapse_negative_edges):
            target_tree = dendropy.Tree.get(
                    data="(A:1,(B:1,C:1):1);",
                    schema="newick",
                    taxon_namespace=self.taxon_namespace,
                    rooting="force-rooted")
            target_tree.encode_bipartitions()
            treesum.TreeSummarizer().summarize_node_ages_on_tree(
                    tree=target_tree,
                    split_distribution=split_distribution,
                    set_edge_lengths=False,
                    collapse_negative_edges=collapse_negative_edges,
                    is_bipartitions_updated=True,
                    )
            ages = {}
            for nd in target_tree.preorder_node_iter():
                key = frozenset(
                        leaf.taxon.label for leaf in nd.leaf_iter())
                ages[key] = nd.age
            return ages

        root_key = frozenset(["A", "B", "C"])
        internal_key = frozenset(["B", "C"])

        # Sanity check on the constructed fixture: without collapsing, the
        # (B,C) child is summarized older than the root, i.e. a negative edge.
        uncollapsed = summarize(collapse_negative_edges=False)
        self.assertGreater(
                uncollapsed[internal_key], uncollapsed[root_key],
                "fixture should produce a negative edge (child older than "
                "parent) when negative edges are not collapsed")

        # With collapsing, the parent's age is raised to its oldest child's
        # age, so no node is older than its parent.
        collapsed = summarize(collapse_negative_edges=True)
        self.assertEqual(collapsed[root_key], uncollapsed[internal_key])
        self.assertGreaterEqual(collapsed[root_key], collapsed[internal_key])

class TestTopologyCounter(dendropytest.ExtendedTestCase):

    def get_regime(self,
            is_rooted,
            is_multifurcating,
            is_weighted,
            tree_offset=0,
            taxon_namespace=None,
            num_trees=500):
        if taxon_namespace is None:
            taxon_namespace = dendropy.TaxonNamespace()
        if is_multifurcating:
            if is_rooted:
                tree_filename = "dendropy-test-trees-multifurcating-rooted.nexus"
            else:
                tree_filename = "dendropy-test-trees-multifurcating-unrooted.nexus"
        else:
            if is_rooted:
                tree_filename = "dendropy-test-trees-n10-rooted-treeshapes.nexus"
            else:
                tree_filename = "dendropy-test-trees-n14-unrooted-treeshapes.nexus"
        source_trees = dendropy.TreeList.get_from_path(
                pathmap.tree_source_path(tree_filename),
                "nexus",
                taxon_namespace=taxon_namespace)
        for tree in source_trees:
            tree.encode_bipartitions()
            tree.key = frozenset(tree.bipartition_encoding)
            tree.total_weighted_count = 0.0
            tree.actual_count = 0
        # if is_weighted:
        #     weights = []
        #     for tree in source_trees:
        #         w = random.uniform(0.1, 10)
        #         tree.weight = w
        #         weights.append(w)
        # else:
        #     weights = [1.0 for i in len(source_trees)]
        test_tree_strings = []
        total_weight = 0.0
        while len(test_tree_strings) < num_trees:
            tree = random.choice(source_trees)
            if len(test_tree_strings) >= tree_offset:
                tree.actual_count += 1
            if is_weighted:
                weight = random.choice([0.25, 1.0, 2.8, 5.6, 11.0,])
                tree.weight = weight
                if len(test_tree_strings) >= tree_offset:
                    tree.total_weighted_count += weight
                    total_weight += weight
            else:
                tree.weight = None
                if len(test_tree_strings) >= tree_offset:
                    tree.total_weighted_count += 1.0
                    total_weight += 1.0
            for nd in tree:
                nd.edge.length = random.uniform(0, 100)
            test_tree_strings.append(tree.as_string(
                schema="newick",
                store_tree_weights=is_weighted,
                suppress_edge_lengths=False,
                suppress_internal_node_labels=True,
                suppress_internal_taxon_labels=True,
                ))
        test_trees_string = "\n".join(test_tree_strings)
        bipartition_encoding_freqs = {}
        source_trees.total_weight = total_weight
        for tree in source_trees:
            tree.frequency = float(tree.total_weighted_count) / total_weight
            bipartition_encoding_freqs[tree.key] = tree.frequency
        return source_trees, bipartition_encoding_freqs, test_trees_string

    def testVariants(self):
        for tree_offset, is_weighted, is_multifurcating, is_rooted in itertools.product( (100,), (False, True, ), (False, True, ), (False, True, ),  ):
        # for tree_offset, is_weighted, is_multifurcating, is_rooted in itertools.product( (0, 100), (True,), (False,), (False,),  ):
            # print("is_rooted: {is_rooted}, is_multifurcating: {is_multifurcating}, is_weighted: {is_weighted}, tree_offset: {tree_offset}".format(
            #     is_rooted=is_rooted,
            #     is_multifurcating=is_multifurcating,
            #     is_weighted=is_weighted,
            #     tree_offset=tree_offset))
            source_trees, bipartition_encoding_freqs, test_trees_string = self.get_regime(
                    is_rooted=is_rooted,
                    is_multifurcating=is_multifurcating,
                    is_weighted=is_weighted,
                    tree_offset=tree_offset)
            ta = dendropy.TreeArray(
                    is_rooted_trees=is_rooted,
                    use_tree_weights=is_weighted,
                    taxon_namespace=source_trees.taxon_namespace,
                    )
            ta.read_from_string(
                    test_trees_string,
                    "newick",
                    tree_offset=tree_offset,
                    store_tree_weights=is_weighted)
            be_to_tree = {}
            for tree in source_trees:
                be_to_tree[tree.key] = tree
            topologies = ta.topologies()
            for tree in topologies:
                b = frozenset(tree.encode_bipartitions())
                # stree = be_to_tree[b]
                # print("{} ({}): {}".format(
                #     calculated_topology_freqs[tree],
                #     ta._split_distribution.calc_normalization_weight(),
                #     (   bipartition_encoding_freqs[b],
                #         stree.actual_count,
                #         stree.total_weighted_count,
                #         source_trees.total_weight,
                #         stree.frequency,
                #         stree.total_weighted_count / source_trees.total_weight,
                #     )))
                self.assertAlmostEqual(
                        tree.frequency,
                        bipartition_encoding_freqs[b])

            calculated_bipartition_encoding_freqs = ta.bipartition_encoding_frequencies()
            for tree in source_trees:
                # if tree.key not in calculated_bipartition_encoding_freqs:
                #     print(tree.actual_count)
                #     print(tree.total_weighted_count)
                #     print(tree.frequency)
                # f1 = bipartition_encoding_freqs[tree.key]
                # f2 = calculated_bipartition_encoding_freqs[tree.key]
                # self.assertAlmostEqual(f1,f2)
                if tree.actual_count == 0:
                    if tree.key in calculated_bipartition_encoding_freqs:
                        self.assertAlmostEqual(calculated_bipartition_encoding_freqs[tree.key], 0)
                else:
                    # self.assertIn(tree.key, calculated_bipartition_encoding_freqs)
                    f1 = bipartition_encoding_freqs[tree.key]
                    f2 = calculated_bipartition_encoding_freqs[tree.key]
                    self.assertAlmostEqual(f1,f2)

    def testSimple(self):
        self.taxon_namespace = dendropy.TaxonNamespace()
        tree1_str = "[&U] (A,(B,(C,(D,E))));"
        tree2_str = "[&U] (B,(C,(D,(A,E))));"
        tree3_str = "[&U] (D,(A,(B,(C,E))));"
        tree4_str = "[&U] (C,(D,(A,(B,E))));"
        tree5_str = "[&U] (A,(E,(B,(C,D))));"
        all_tree_strs = [tree1_str, tree2_str, tree3_str, tree4_str, tree5_str]
        weights = [8, 5, 4, 2, 1]
        test_tree_strs = []
        for idx, tree_str in enumerate(all_tree_strs):
            test_tree_strs.extend([tree_str] * weights[idx])
        test_trees = dendropy.TreeList.get_from_string(
                "\n".join(test_tree_strs),
                'newick',
                taxon_namespace=self.taxon_namespace)
        # expected_freq_values = [float(i)/sum(weights) for i in weights]
        expected_trees = dendropy.TreeList.get_from_string(
                "\n".join(all_tree_strs),
                'newick',
                taxon_namespace=self.taxon_namespace)
        expected_freqs = {}
        for idx, tree in enumerate(expected_trees):
            b = frozenset(tree.encode_bipartitions())
            expected_freqs[b] = float(weights[idx])/sum(weights)
        ta = test_trees.as_tree_array()
        topologies = ta.topologies()
        self.assertEqual(len(topologies), len(expected_freqs))
        for tree in topologies:
            b = frozenset(tree.encode_bipartitions())
            self.assertAlmostEqual(tree.frequency, expected_freqs[b])

if __name__ == "__main__":
    unittest.main()
