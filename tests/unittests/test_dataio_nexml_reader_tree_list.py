# !/usr/bin/env python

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
Tests for general NEXML tree list reading.
"""

import copy
import sys
import os
import unittest
import dendropy
sys.path.insert(0, os.path.abspath(os.path.dirname(__file__)))
from support import dendropytest
from support import standard_file_test_trees
import tests.unittests.base_standard_trees_parsing_test_cases as base_standard_trees_parsing_test_cases
from support import curated_test_tree
from support import pathmap

class NexmlStandardTreeParsingTestCase(
        base_standard_trees_parsing_test_cases.StandardTreesParsingTestCase,
        standard_file_test_trees.NexmlTestTreesChecker,
        dendropytest.ExtendedTestCase):

    @classmethod
    def setUpClass(cls):
        standard_file_test_trees.NexmlTestTreesChecker.create_class_fixtures(cls)

    ## NOTE: many tests are in standard_file_test_trees.StandardTreeParsingTestCase !! ##

    def test_collection_comments_and_annotations(self):
        for tree_file_title in (
                "dendropy-test-trees-multifurcating-rooted-annotated",
                "dendropy-test-trees-n33-unrooted-annotated-x10a",
                ):
            tree_reference = copy.deepcopy(dict(standard_file_test_trees._TREE_REFERENCES[tree_file_title]))
            expected_non_metadata_comments = tree_reference["tree_list_comments"]
            expected_metadata = tree_reference["tree_list_metadata"]
            tree_filepath = self.schema_tree_filepaths[tree_file_title]
            tree_list = dendropy.TreeList.get_from_path(
                    tree_filepath,
                    "nexml")
            expected_comments = expected_non_metadata_comments
            self.compare_annotations_to_json_metadata_dict(
                    tree_list,
                    expected_metadata)
            if self.__class__.is_check_comments:
                self.assertEqual(len(tree_list.comments), len(expected_comments))
                self.assertEqual(set(tree_list.comments), set(expected_comments))
            self.verify_standard_trees(
                    tree_list=tree_list,
                    tree_file_title=tree_file_title,
                    tree_offset=0)


class NexmlAnnotationTypeCoercionTestCase(unittest.TestCase):

    def _read_tree_list_annotations(self, meta_xml):
        nexml = (
            '<?xml version="1.0" encoding="ISO-8859-1"?>\n'
            '<nex:nexml version="0.9"\n'
            '    xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance"\n'
            '    xmlns:xml="http://www.w3.org/XML/1998/namespace"\n'
            '    xmlns:nex="http://www.nexml.org/2009"\n'
            '    xmlns="http://www.nexml.org/2009"\n'
            '    xmlns:xsd="http://www.w3.org/2001/XMLSchema#"\n'
            '    xmlns:dp="http://dendropy.org/ns#">\n'
            '    <otus id="otus1"><otu id="otu1" label="A"/></otus>\n'
            '    <trees id="trees1" otus="otus1">\n'
            + meta_xml
            + '        <tree id="tree1" xsi:type="nex:FloatTree">\n'
            '            <node id="n1" root="true" otu="otu1"/>\n'
            '        </tree>\n'
            '    </trees>\n'
            '</nex:nexml>\n'
        )
        tree_list = dendropy.TreeList.get(data=nexml, schema="nexml")
        return {a.name: a.value for a in tree_list.annotations}

    def test_exact_datatype_matching_without_substring_coercion(self):
        anns = self._read_tree_list_annotations(
            '        <meta xsi:type="nex:LiteralMeta" property="dp:bool_true" datatype="xsd:boolean" content="true"/>\n'
            '        <meta xsi:type="nex:LiteralMeta" property="dp:bool_false" datatype="xsd:boolean" content="false"/>\n'
            '        <meta xsi:type="nex:LiteralMeta" property="dp:bool_sub" datatype="xsd:bool" content="yes"/>\n'
            '        <meta xsi:type="nex:LiteralMeta" property="dp:an_sub" datatype="xsd:an" content="hello"/>\n'
            '        <meta xsi:type="nex:LiteralMeta" property="dp:range_exact" datatype="dp:decimalRange" content="1.5 2.5"/>\n'
            '        <meta xsi:type="nex:LiteralMeta" property="dp:range_sub" datatype="dp:decimal" content="1.5 2.5"/>\n'
            '        <meta xsi:type="nex:LiteralMeta" property="dp:seq_exact" datatype="nex:ContinuousSeq" content="3.0 4.0"/>\n'
            '        <meta xsi:type="nex:LiteralMeta" property="dp:seq_sub" datatype="nex:Seq" content="3.0 4.0"/>\n'
        )
        self.assertIs(anns["bool_true"], True)
        self.assertIs(anns["bool_false"], False)
        self.assertEqual(anns["bool_sub"], "yes")
        self.assertEqual(anns["an_sub"], "hello")
        self.assertEqual(anns["range_exact"], [1.5, 2.5])
        self.assertEqual(anns["range_sub"], "1.5 2.5")
        self.assertEqual(anns["seq_exact"], [3.0, 4.0])
        self.assertEqual(anns["seq_sub"], "3.0 4.0")

    def test_invalid_float_list_annotations_fall_back_to_string(self):
        anns = self._read_tree_list_annotations(
            '        <meta xsi:type="nex:LiteralMeta" property="dp:bad_range" datatype="dp:decimalRange" content="1.0 nope"/>\n'
            '        <meta xsi:type="nex:LiteralMeta" property="dp:bad_seq" datatype="nex:ContinuousSeq" content="bad"/>\n'
        )
        self.assertEqual(anns["bad_range"], "1.0 nope")
        self.assertEqual(anns["bad_seq"], "bad")


if __name__ == "__main__":
    unittest.main()
