#!/usr/bin/env python3



import os.path, sys, re
import subprocess as sp
from pathlib import Path

# pyFlashDoc.py is FLASH_HOME/tools/scripts/setup.py
# FLASH_HOME is the parent of directory having setup.py 
flashHome = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(sys.argv[0])))))
buildDir = os.path.join(flashHome,'pyDocs/build')
pyFlashDocs = os.path.dirname(os.path.abspath(sys.argv[0]))
sys.path.insert(0, os.path.join(flashHome, "bin"))

from globals import *   # GVars, opts and SetupError
from unitUtils import * # for UnitList class

unitreg = re.compile(r"(^|/)[A-Z][^/]*(?=(/|$))")

def pullunitname(name):
    m = unitreg.search(name)
    if not m:
       print (name," did not match. Programming Error")
       sys.exit(1)
    else:
       return name[:m.end()]

def setupFlash():
    sp.run([flashHome + '/setup', 'python'], capture_output=True)
    try :
        os.makedirs(buildDir)
    except FileExistsError:
        pass
    os.chdir(buildDir)
    sp.run(['cmake', '-DCMAKE_BUILD_TYPE=Debug', '..'])
    sp.run(['make'])
    Path(os.path.join(buildDir,'flash/__init__.py')).touch()
    Path(os.path.join(buildDir,'flash/pyFlash4/__init__.py')).touch()

def getAllRP():
   # Initialize other related directory names
   GVars.init(flashHome)
   os.chdir(GVars.sourceDir)

   ulist = [] # list of all units
   for root, dirs, files in os.walk("."):
     if ".svn" in dirs:
       dirs.remove(".svn")
     dirs.sort()
     ulist.extend([os.path.normpath(os.path.join(root, dir)) for dir in dirs])

   unitList = UnitList(ignorePP=True)
   unitList.addUnits(ulist)
   # The following string argument will be appended to "plot_var_" to
   # create an entry for "plot_var_<N>, ..." in the report files.
   # Replace by 0 if you prefer.
   rpInfo = unitList.getRPInfo(0,warn=None)

   # list of top level locations
   locs = set( [ pullunitname(x[0]) for x in rpInfo.keys() ] )
   ddocs = os.path.join(GVars.flashHomeDir,"docs","designDocs")
   rpInfo.writeRPpy(os.path.join(buildDir, 'flash/parm.py'),wrap=1000)

def main():
    setupFlash()
    getAllRP()
    os.chdir(pyFlashDocs)
    sp.run(["make", "html"])

if __name__ == '__main__':
    main()
