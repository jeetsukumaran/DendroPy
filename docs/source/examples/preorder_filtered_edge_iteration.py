#! /usr/bin/env python
# -*- coding: utf-8 -*-

import dendropy

mle = dendropy.Tree.get(
    path='pythonidae.mle.nex',
    schema='nexus')
short = lambda edge: edge.length is not None and edge.length < 0.01
for edge in mle.postorder_edge_iter(short):
    print(edge.length)
