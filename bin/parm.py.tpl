"""
.. _Parm

Parm
----

Declares all of the available runtime parameters in your simulation as the appropriate 
:py:meth:`rp[Int|Real|Log|Str] <flash.pyFlash4.RP>` class. Values can be set with the :py:meth:`~flash.pyFlash4.RP.rpInt.__call__` attribute 
, or with the :py:meth:`~flash.pyFlash4.Rp.rpInt.getVal`.
Retrieval can also be done with :py:meth:`~flash.pyFlash4.RP.rpInt.setVal`.

.. code-block:

    parm.gamma(1.4)
    parm.gamma.setVal(1.4)
    gamma = parm.gamma.getVal()

"""


import flash.pyFlash4.RP as rp

%(parameters)s

from flash.pyFlash4.RP import rp_getOpt

import inspect
import importlib
import pathlib
import os
import ast
import argparse

class ImportAnalyzer(ast.NodeVisitor):
    parmAlias = 'parm'
    impParm = 'import parm'
    def visit_Import(self, node):
        for alias in node.names:
            if alias.name == 'flash.parm' and alias.asname : 
                self.parmAlias = alias.asname
                self.impParm = ast.unparse(node)

class ExceptFilter(ast.NodeTransformer):

    def __init__(self,node):
        ia = ImportAnalyzer()
        ia.visit(node)
        self.parmAlias = ia.parmAlias
        self.impParm = ia.impParm

    def visit_Expr(self, node):       
        self.generic_visit(node)
        # filter out any parm calls that don't exist
        if hasattr(node.value.func, 'value'):
            if isinstance(node.value.func.value, ast.Name):  
                pAlias = node.value.func.value.id
                pAttr  = node.value.func.attr
                if pAlias == self.parmAlias:
                    exec(self.impParm)
                    if pAttr not in dir(locals()[pAlias]):
                        lowerLocals = [x.lower() for x in dir(locals()[pAlias])]
                        if pAttr.lower() in lowerLocals:
                            node.value.func.attr = dir(locals()[pAlias])[lowerLocals.index(pAttr.lower())]
                            return node

                        print(%(warnmsg)s)
                        return None
        return node                           # keep other nodes unchanged

def setParms():
    try:
        parfile, exists = rp_getOpt("-pypar_file", 1)
        if exists == 0: parfile = "flashPar.py"
        parfile = parfile.strip()
        if (not os.path.isfile(parfile)): raise OSError("No python parmfile " + parfile)

        parfileMod = str(pathlib.Path(parfile).with_suffix(''))
        flashPar = importlib.import_module(parfileMod)
        node = ast.parse(inspect.getsource(flashPar.parms))
        filterNode = ExceptFilter(node).visit(node)
        exec(compile(filterNode,"",mode="exec"))
        locals()['parms']()


    except ModuleNotFoundError as e:
        print("[parm.py] WARNING ")
        print(e)
        pass


