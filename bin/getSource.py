#!/usr/bin/env python3

from globals import *

import glob
import os
import sys
import textwrap

objs = ['.o', '.mod', '.MOD']
exts = ['.f', '.F', '.f90', '.F90', '.c', '.cxx']

def isfile_casesensitive(path,fname,dirList):
    fullpath = os.path.join(path,fname)
    if not os.path.isfile(fullpath): return False   # exit early
    # directory, filename = os.path.split(path)
    return fname in dirList

def findObj(fObj, ob, path, dirList):
    fObj = fObj.replace('\\','')
    for ext in exts:
        fsrc = fObj.replace(ob,ext)
        if (isfile_casesensitive(path , fsrc, dirList)):
            return (fsrc)
    raise ValueError


def parseMakefile(makefile, path):
    dirList = os.listdir(path)
    sources = []
    fid = open(os.path.join(path,makefile),'r')
    unit = False
    for line in fid:
        if(line.strip().startswith('#')): continue
        objline = line
        if ('=' in line): 
            objline = line.split('=')[1]
            unit = True
        if unit :
            items = objline.split()
            for item in items:
                for ob in objs:
                    if ob in item:
                        try:
                            sources.append(findObj(item,ob,path,dirList))
                        except ValueError:
                            print("object file not found: ", item)
                            sys.exit(1)
            if '\\' not in objline: unit=False
    fid.close()
    return set(sources)


def genCMakeObjects(local=False):
    path = ''
    if not(local): path = os.path.join(GVars.flashHomeDir,GVars.objectDir)
    makefiles = glob.glob(os.path.join(path,'Makefile.*'))
    makefiles.sort()
    sources = []
    try:
       makefiles.remove('Makefile.h')
    except ValueError:
       pass  # if not found dont bother 
    for makefile in makefiles:
        mSources =  parseMakefile(makefile,path)
        sources = sources + list(mSources)
    try:
        sources.remove('Flash.F90')
    except ValueError:
        pass

    sources = " ".join(sources)
    sources = "set(_sources " + sources + ")"
    sources = " \n".join(textwrap.wrap(sources, width=80, subsequent_indent='   '))
    fid = open('objects.cmake', 'w')
    fid.write(sources)
    fid.close()


if __name__ == "__main__":
    genCMakeObjects(local=True)
