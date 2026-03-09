
# code to generate files, e.g. makefiles, Flash.h, mapVartoString and the like
# some of them just calculate certain strings and use the template

__all__ = [ "generateFlashDefines",
            "generatePm3RPDefines",
            "writeSimulationFiles",
            "generateMakefile",
            "generateCMakeFiles",
            "generatePyH",
            "generateHypreInit",
            "generateBuildstampGenerator",
          ]

##############################################

import globals
from globals import *   # GVars and SetupError
from utils import *
from tplUtils import *  # for Template class
from libUtils import *  # for getLibFlags
from lazyFile import * # for LazyFile class
from getSource import genCMakeObjects

import string, time, os, re, glob, shutil, sys, itertools, types

###############################################################

def generatePyH(fname):
    """ generates the constantsH.py"""
    commentStartP = re.compile("^\#if 0")
    commentStopP = re.compile("^#endif")
    defineP = re.compile("^\#define\s*(\S+)\s*(.+)$")
    # fname = os.path.join(GVars.sourceDir,"Simulation/constants.h")
    defines = []
    comment = False
    with open(fname,'r') as fid:
        for line in fid:
            if comment:
                comment = re.search(commentStopP,line)
                continue
            comment = re.search(commentStartP,line)
            define  = re.search(defineP, line)
            if define:
                wLine = "%s = %s\n" % (define.group(1), define.group(2))
                define  = re.sub("ACHAR(.*\))", "chr\\1", wLine)
                defines.append(define)
    
    base = os.path.basename(fname)[:-2] + "H"
    fout = base + ".py"
    with open(fout, 'w') as fid: 
        fid.write("""\
\"\"\"\n\
%s\n\n\
binds ``#defines`` statements from %s\n\
\"\"\"\n\n\
"""% (base, os.path.basename(fname)))
        fid.write(''.join(defines))
    


def generateFlashDefines(configInfo):
    """ Generate Flash.h using template """

    # sub routine
    def makeDefines(tmpList, strname, num, preStr="#define ", midStr=" " ):
      # if dictionary then extract keys
      # if len(tmpList) == 0: return tmpList
      if isinstance(tmpList,dict): tmpLlist = list(tmpList.keys())
      tmpList = list(map(str.upper,tmpList))
      ans = []
      i = num
      for up_str in tmpList:
        i += 1
        ans.append("%s%s_%s%s%d" % (preStr,up_str,strname,midStr,i))
      return "\n".join(ans)+"\n"
    def makeDefinesR(tmpList, strname, num, preStr="#define ", midStr=" " ):
      #reverses order of tmpList & strname in output
      # if dictionary then extract keys
      if isinstance(tmpList,dict): tmpLlist = list(tmpList.keys())
      tmpList = list(map(str.upper,tmpList))
      ans = []
      i = num
      for up_str in tmpList:
        i += 1
        ans.append("%s%s_%s%s%d" % (preStr,strname,up_str,midStr,i))
      return "\n".join(ans)+"\n"



    fname = os.path.join(GVars.flashHomeDir,GVars.objectDir,globals.FlashDefinesFilename)
    tname = os.path.join(GVars.binDir,globals.FlashDefinesTemplate)
    GVars.out.put('generating %s' % globals.FlashDefinesFilename,globals.INFO)
    pyfname = os.path.join(GVars.flashHomeDir,GVars.objectDir,globals.pyFlashDefinesFilename)
    pytname = os.path.join(GVars.binDir,globals.pyFlashDefinesTemplate)
    GVars.out.put('generating %s' % globals.pyFlashDefinesFilename,globals.INFO)

    # compute necessary values
    tpl = Template(tname)

    # stuff from GVars
    tpl['ndim'] = GVars.dimension
    tpl['maxblocks'] = GVars.maxblocks
    tpl['nguard'] = configInfo['GUARDCELLS']
    if GVars.setupVars.get("fixedBlockSize"):
       tpl['fixedblocksize'] = 1
    else: tpl['fixedblocksize'] = 0

    tpl['nxb'] = GVars.nxb
    tpl['nyb'] = GVars.nyb
    tpl['nzb'] = GVars.nzb

    tpl['gridGeometry'] = GVars.gridGeometry
    tpl['curvilinear']  = GVars.curvilinear

    tpl['strictParams'] = GVars.strictParams

    if GVars.setupVars.get("npg"):
       tpl['npg'] = 1
    else: tpl['npg'] = 0

    # counts of various things
    if configInfo['variable']:
       tpl['nvars'] = len(configInfo['variable'])
    else: tpl['nvars'] = 1
    tpl['nspecies'] = configInfo['nspecies']
    tpl['nmass_scalars'] = configInfo['nmassscalars']
    tpl['nmultifluid'] = configInfo['nmultifluid']
    tpl['nfacevars'] = len(configInfo['facevar'])
    tpl['nflux'] = len(configInfo['FLUX'])
    tpl['nedge'] = 0
    for unit in GVars.topUnitNames:
        tpl['nedge'] = max(tpl['nedge'],configInfo[unit]['NEDGE'])
    tpl['nrealprops'] = configInfo['n_real_props']
    tpl['nscratchvars'] = len(configInfo['SCRATCHVAR'])
    tpl['nscratchcentervars'] = len(configInfo['SCRATCHCENTERVAR'])
    tpl['nscratchfacexvars'] = len(configInfo['SCRATCHFACEXVAR'])
    tpl['nscratchfaceyvars'] = len(configInfo['SCRATCHFACEYVAR'])
    tpl['nscratchfacezvars'] = len(configInfo['SCRATCHFACEZVAR'])
    tpl['max_plot_vars'] = configInfo['max_plot_vars']

    # sets of # defines
    tpl["ppDefines"] = configInfo['ppdefines']
    tpl["variableDefines"] = makeDefines(configInfo['variable'], "VAR", 0)
    tpl["speciesDefines"]  = makeDefines(configInfo['species'], "SPEC", tpl['nvars'])   
    tpl["massscalarsDefines"]  = makeDefines(configInfo['massscalars'], "MSCALAR", 
                                 tpl['nvars']+tpl['nspecies'])
    tpl["nmassscalar_groups"]  = len(configInfo["MASS_SCALAR_GROUPS"])
    tpl["multifluidDefines"] = makeDefinesR(configInfo['multifluid'], "MF", 0)
    tpl["multifluidDefines_A"] = makeDefinesR(configInfo['multifluid'], "MFA",
                                 tpl['nvars']+tpl['nspecies']+tpl['nmass_scalars'])
    tpl["multifluidDefines_B"] = makeDefinesR(configInfo['multifluid'], "MFB",
                                 tpl['nvars']+tpl['nspecies']+tpl['nmass_scalars']+tpl['nmultifluid'])
    tpl["facevarDefines"]  = makeDefines(configInfo['facevar'], "FACE_VAR", 0)
    tpl["fluxDefines"]     = makeDefines(configInfo['flux'], "FLUX", 0)

    edgeDefines = []
    nedgDefines = []
    for tun in GVars.topUnitNames:
        unit = os.path.basename(tun)
        unitEdges = makeDefines(configInfo[tun]['EDGE'], "%s_EDGE" % unit.upper(), 0)
        if unitEdges == '\n': continue
        edgeDefines.extend(unitEdges)
        if configInfo[tun]['NEDGE']> 0:nedgDefines.append("#define %s_NEDGE %d" % (unit.upper() , configInfo[tun]['NEDGE']))
    tpl["edgeDefines"] = ''.join(edgeDefines)
    tpl["nedgDefines"] = '\n'.join(nedgDefines)

    tpl["scratchvarDefines"]  = makeDefines(configInfo['scratchvar'], "SCRATCH_GRID_VAR", 0)
    tpl["scratchcentervarDefines"]  = makeDefines(configInfo['scratchcentervar'], "SCRATCH_CENTER_VAR", 0)
    tpl["scratchfacexvarDefines"]  = makeDefines(configInfo['scratchfacexvar'], "SCRATCH_FACEX_VAR", 0)
    tpl["scratchfaceyvarDefines"]  = makeDefines(configInfo['scratchfaceyvar'], "SCRATCH_FACEY_VAR", 0)
    tpl["scratchfacezvarDefines"]  = makeDefines(configInfo['scratchfacezvar'], "SCRATCH_FACEZ_VAR", 0)

    if configInfo['PARTICLEPROP']:
       tpl["partpropDefines"] = makeDefines(configInfo['realproperty'], "PART_PROP", 0)
    else: tpl["partpropDefines"] = ""

    tpl['nparticletypes'] = configInfo['nparticletypes']    
    tpl["particletypeDefines"]  = makeDefines(configInfo['particletype'], "PART_TYPE", 0)

#  The use of mfrac_specDefine is a leftover from times when we used to enforce that there
#  was always one mass fraction variable in UNK (giving it the name MFRAC_SPEC if no
#  mass fractions were defined in any Config file), like this:
##     if len(configInfo['species']) == 0:
##         tpl["mfrac_specDefine"] = "#define MFRAC_SPEC %s" % str(tpl["nvars"]+1) 
    tpl["mfrac_specDefine"] = ""
    
    # non-replicated unk vars
    chain = itertools.chain
    def starts(xs):
        n = 0
        for x in xs:
            yield n; n += x
        yield n
    
    nonrep = configInfo['NONREP']
    tp2fmt = { 'MASS_SCALAR':'%s_MSCALAR', 'VARIABLE':'%s_VAR'}
    tpl["nonrepDefines"] = ''.join(chain([ \
        '#define %s_NONREP %d\n' % (name, i+1) + \
        '#define %s_NONREP_LOC2UNK(loc) (%s)\n' % (name, rec['nlocs'] > 0 and ('(loc)-1+'+(tp2fmt[rec['tp']] % (rec['locf'] % 1))) or '-1') + \
        '#define %s_NONREP_MAXLOCS %d\n' % (name, rec['nlocs']) + \
        '#define %s_NONREP_RPCOUNT "%s"\n' % (name, rec['rpcount']) \
        for i,(name,rec) in enumerate(nonrep.items()) \
    ], [ \
        '#define NONREP_COUNT %d\n' % len(nonrep), \
        '#define NONREP_NAMEF_FLAT_LWR "%s"\n' % ''.join([ rec['namef'] for rec in nonrep.values() ]).lower(), \
        '#define NONREP_NAMEF_START (/%s/)\n' % ','.join([ str(x+1) for x in starts([ len(rec['namef']) for rec in nonrep.values() ]) ]), \
        '#define NONREP_MAXLOCS (/%s/)\n' % ','.join(['0'] + [ str(rec['nlocs']) for rec in nonrep.values() ]), \
        '#define NONREP_LOCUNK1 (/%s/)\n' % ','.join(['0'] + [ rec['nlocs'] > 0 and (tp2fmt[rec['tp']] % (rec['locf'] % 1)) or '-1' for rec in nonrep.values() ]), \
        '#define NONREP_RPCOUNT_FLAT "%s"\n' % ''.join([ rec['rpcount'] for rec in nonrep.values() ]), \
        '#define NONREP_RPCOUNT_START (/%s/)\n' % ','.join([ str(x+1) for x in starts([ len(rec['rpcount']) for rec in nonrep.values() ]) ]) \
    ]))
    
    # write the file if it really changed
    tpl.generate(fname)
    GVars.out.put('writing %s' % fname,globals.INFO)

    #we turn our attention now to the variable definitions for pyFlash
    pytpl = Template(pytname)

    pytpl['ndim'] = GVars.dimension
    pytpl['nvars'] = tpl['nvars']
    pytpl['nspecies'] = tpl['nspecies']
    pytpl['nmass_scalars'] = tpl['nmass_scalars']
    pytpl['nmassscalar_groups'] = tpl['nmassscalar_groups']
    pytpl['nmultifluid'] = tpl['nmultifluid']
    pytpl['nfacevars'] = tpl['nfacevars']


    pytpl["pyVariableDefines"] = makeDefines(configInfo['variable'], "VAR", -1, preStr='', midStr=' = ')
    pytpl["pyspeciesDefines"]  = makeDefines(configInfo['species'], "SPEC", pytpl['nvars']-1, preStr='', midStr=' = ')   
    pytpl["pymassscalarsDefines"]  = makeDefines(configInfo['massscalars'], "MSCALAR", 
                                 pytpl['nvars']+pytpl['nspecies']-1, preStr='', midStr=' = ')
    pytpl["pymultifluidDefines"] = makeDefinesR(configInfo['multifluid'], "MF", -1, preStr='', midStr=' = ')
    pytpl["pymultifluidDefines_A"] = makeDefinesR(configInfo['multifluid'], "MFA",
                                 pytpl['nvars']+pytpl['nspecies']+pytpl['nmass_scalars']-1, preStr='', midStr=' = ')
    pytpl["pymultifluidDefines_B"] = makeDefinesR(configInfo['multifluid'], "MFB",
                                 pytpl['nvars']+pytpl['nspecies']+pytpl['nmass_scalars']+pytpl['nmultifluid']-1, preStr='', midStr=' = ')
    pytpl["pyfacevarDefines"]  = makeDefines(configInfo['facevar'], "FACE_VAR", -1, preStr='', midStr=' = ')
    pytpl["pyppDefines"] = configInfo['pyppdefines']

    pytpl.generate(pyfname)
    GVars.out.put('writing %s' % fname,globals.INFO)


def generatePm3RPDefines(configInfo):
    """ Generate amr_runtime_parameters using template """

    fname = os.path.join(GVars.flashHomeDir,GVars.objectDir,globals.Pm3RPFilename)
    # Use template in the object directory if it exists, otherwise the bin directory
    tname = os.path.join(GVars.flashHomeDir,GVars.objectDir,globals.Pm3RPTemplate)
    if not os.path.isfile(tname):
        tname = os.path.join(GVars.binDir,globals.Pm3RPTemplate)
    GVars.out.put('generating %s' % globals.Pm3RPFilename,globals.INFO)

    # compute necessary values
    tpl = Template(tname)

    # stuff from GVars
    tpl['ndim'] = GVars.dimension
    tpl['maxblocks'] = GVars.maxblocks
    tpl['nguard'] = configInfo['GUARDCELLS']
    if GVars.setupVars.get("fixedBlockSize"):
       tpl['fixedblocksize'] = 1
    else: tpl['fixedblocksize'] = 0

    tpl['nxb'] = GVars.nxb
    tpl['nyb'] = GVars.nyb
    tpl['nzb'] = GVars.nzb

    if GVars.setupVars.get("npg"):
       tpl['npg'] = 'T'
    else: tpl['npg'] = 'F'

    if GVars.curvilinear:
       tpl['curvilinear'] = 'T'
    else: 
        tpl['curvilinear'] = 'F'

    if (GVars.gridGeometry==globals.GRID_GEOM_UNDEF):
       tpl['cartesian_eff'] = 'T'
       tpl['cartesian'] = 'F'
       tpl['noncartesian'] = 'F'
    elif (GVars.gridGeometry==globals.GRID_GEOM_CARTESIAN):
       tpl['cartesian_eff'] = 'T'
       tpl['cartesian'] = 'T'
       tpl['noncartesian'] = 'F'
    else: 
       tpl['cartesian_eff'] = 'F'
       tpl['cartesian'] = 'F'
       tpl['noncartesian'] = 'T'

    # counts of various things
    if configInfo['variable']:
       tpl['nvars'] = len(configInfo['variable'])
    else: tpl['nvars'] = 1
    tpl['nspecies'] = configInfo['nspecies']
    tpl['nmass_scalars'] = configInfo['nmassscalars']
    tpl['nfacevars'] = len(configInfo['facevar'])
    tpl['nflux'] = len(configInfo['FLUX'])

    # some defines derived from the previous ones
    tpl["nunk_vars"] = tpl["nvars"] + tpl["nspecies"] + tpl["nmass_scalars"]
    tpl["nfluxes"] = tpl["nflux"] + tpl["nspecies"] + tpl["nmass_scalars"]

    if 'NBOUNDARIES' in configInfo['PPDEFINES'] and configInfo['PPDEFINES']['NBOUNDARIES']:
        tpl["nboundaries"] = configInfo['PPDEFINES']['NBOUNDARIES']
    else:
        tpl["nboundaries"] = 2*tpl["ndim"]

    # write the file if it really changed
    tpl.generate(fname)
    GVars.out.put('writing %s' % fname,globals.INFO)


def writeSimulationFiles(configInfo):
    """
    'configInfo' is an instance of class UnitUnion
    """
    ## This function generates all the Simulation_*.F90 files
    ## which setup needs to generate.

    ## mapIntToStr: maps a variable enumerated constant to str.
    ## mapStrToVar: reverse of above map 
    ## mapParticlesVar: returns the variable a particle property maps to
    ##
    ## Handles: UNK vars, Fluxes, Particle Properties
    ##
    ## These functions are useful with IO so we know
    ## which variables we are outputing in terms of a string
    ## rather than a number

    def handleblock(vars,keys,mapblock,dictkey):
        # vars and keys are modified in place
        x = 0
        tpl = "(%s * MAPBLOCKSIZE)+ %%2d" % mapblock
        for v in configInfo[dictkey]:
            x += 1
            vars.append(v.lower())
            keys.append(tpl % x)

    def handlemap (part_keys, var_keys, var_types, var_type, mapblock, dictkey):
        #creates the set of keys for mappings from the pairs in dictkey
        for v in configInfo[dictkey]:
            tmpkey = "%s_PART_PROP" % v[0]
            tmpvar = "%s_%s" %(v[1], var_type)
            part_keys.append(tmpkey.upper())
            var_keys.append(tmpvar.upper())
            var_types.append(mapblock.upper())


    #EOS functions:
    #---------------------------------------------------------------------------
    #Returns an EOS dictionary initialised to NONEXISTENT.
    def makeEosVarDict():
        dEos = {}
        for eosKey in GVars.eosStaticList:
            dEos[eosKey.upper()]=(GVars.nonexistent,GVars.nonexistent)
        return dEos


    #Fill/update the EOS dictionary with values.  Can be called multiple
    #times to update the pre-existing values in the dictionary.
    def associateEosVars(eosVarDict, zippedData, strSuffix, mfType=None):
        for (scratchVar, eosMapIn, eosMapOut) in zippedData:
            #scratchVarStr is the pre-processor definition.
            if mfType == None:
                scratchVarStr = scratchVar.upper() + strSuffix
            elif mfType == 'MF':
                scratchVarStr = strSuffix + scratchVar.upper()


            i = eosMapIn.upper()
            if i in eosVarDict:
                (dIn,dOut) = eosVarDict[i]
                if dIn != scratchVarStr and dIn != "NONEXISTENT":
                    GVars.out.put('%s: Conflicting specifications for EOSMAPIN: %s - %s and %s,%s.' %
                                  ("WARNING",eosMapIn,dIn,scratchVarStr," ignoring the latter"),
                                  globals.WARN)
                else:
                    eosVarDict[i] = (scratchVarStr,dOut)

            i = eosMapOut.upper()
            if i in eosVarDict:
                (dIn,dOut) = eosVarDict[i]
                if dOut != scratchVarStr and dOut != "NONEXISTENT":
                    raise SetupError('Conflicting specifications for EOSMAPOUT: %s - %s and %s.' %
                                     (eosMapOut,dOut,scratchVarStr))
                eosVarDict[i] = (dIn,scratchVarStr)


    #Returns a list of EOS Fortran code.
    def makeEosPrintableString(eosVarDict, eosStr):
        tplList = []; tmp1 = []; tmp2 = []
        for (var, (eosIn, eosOut)) in list(eosVarDict.items()):
            fixedStr = eosStr + '(EOSMAP_' + var
            tmp1.append(fixedStr + ',EOSIN) = ' + eosIn)
            tmp2.append(fixedStr + ',EOSOUT) = ' + eosOut)
        tplList.append("!1. EOS input variables:")
        tplList.extend(tmp1)
        tplList.append("!2. EOS output variables:")
        tplList.extend(tmp2)
        return tplList
    #---------------------------------------------------------------------------


    GVars.out.put('generating Simulation mapping files',globals.INFO)

    # All unk variables and their keys
    if configInfo['variable']:
       vars = [v.lower() for v in configInfo['variable']]
    else: vars = ["dummy"]
    vars.extend([v.lower() for v in configInfo['species']])
    vars.extend([v.lower() for v in configInfo['massscalars']])
    vars.extend(['mfa_%s'%v.lower() for v in configInfo['multifluid']])
    vars.extend(['mfb_%s'%v.lower() for v in configInfo['multifluid']])
    # compute their corresponding keys starting from 1
    keys = []
    for x in range(len(vars)):
        keys.append("(MAPBLOCK_UNK  * MAPBLOCKSIZE) + %2d" % (x+1))

    # add fluxes and their keys
    handleblock(vars,keys,"MAPBLOCK_FLUX","flux")
    # add edges and their keys
    # handleblock(vars,keys,"MAPBLOCK_EDGE","edge")
    # add particle properties and keys
    handleblock(vars,keys,"MAPBLOCK_PART","realproperty")
    # add scratch vars and their keys
    handleblock(vars,keys,"MAPBLOCK_SCRATCH","scratchvar")
    # add face vars and their keys
    handleblock(vars,keys,"MAPBLOCK_FACES","facevar")
    # add scratch center vars and their keys
    handleblock(vars,keys,"MAPBLOCK_SCRATCH_CENTER","scratchcentervar")
    # add scratch face vars and their keys
    handleblock(vars,keys,"MAPBLOCK_SCRATCH_FACEX","scratchfacexvar")
    handleblock(vars,keys,"MAPBLOCK_SCRATCH_FACEY","scratchfaceyvar")
    handleblock(vars,keys,"MAPBLOCK_SCRATCH_FACEZ","scratchfacezvar")



    part_keys = []
    var_keys = []
    var_types = []
    #add unk vars to particle maps
    handlemap(part_keys, var_keys, var_types, "VAR", "PARTICLEMAP_UNK", "particlemaps_variable")
    #add mass scalars to particle maps
    handlemap(part_keys, var_keys, var_types, "MSCALAR", "PARTICLEMAP_UNK", "particlemaps_mscalar")
    #add species to particle maps
    handlemap(part_keys, var_keys, var_types, "SPEC", "PARTICLEMAP_UNK", "particlemaps_species")
    #add scratchvars to particle maps
    handlemap(part_keys, var_keys, var_types, "SCRATCH_GRID_VAR", "PARTICLEMAP_SCRATCH", "particlemaps_scratchvar")
    #add x-facevars to particle maps
    handlemap(part_keys, var_keys, var_types, "FACE_VAR", "PARTICLEMAP_FACEX", "particlemaps_facex")
    #add y-facevars to particle maps
    handlemap(part_keys, var_keys, var_types, "FACE_VAR", "PARTICLEMAP_FACEY", "particlemaps_facey")
    #add z-facevars to particle maps
    handlemap(part_keys, var_keys, var_types, "FACE_VAR", "PARTICLEMAP_FACEZ", "particlemaps_facez")
    #add scratchcentervars to particle maps
    handlemap(part_keys, var_keys, var_types, "SCRATCH_CENTER_VAR", "PARTICLEMAP_SCRATCH_CTR", "particlemaps_scratchcentervar")
    #add scratchfacexvars to particle maps
    handlemap(part_keys, var_keys, var_types, "SCRATCH_FACEX_VAR", "PARTICLEMAP_SCRATCH_FACEX", "particlemaps_scratchfacexvar")
    #add scratchfaceyvars to particle maps
    handlemap(part_keys, var_keys, var_types, "SCRATCH_FACEY_VAR", "PARTICLEMAP_SCRATCH_FACEY", "particlemaps_scratchfaceyvar")
    #add scratchfacezvars to particle maps
    handlemap(part_keys, var_keys, var_types, "SCRATCH_FACEZ_VAR", "PARTICLEMAP_SCRATCH_FACEZ", "particlemaps_scratchfacezvar")

    # partition: given a list (u,v) returns a dictionary from u to a list of v
    # xs: iterator of pairs to partition
    def partition(xs):
        d = {}
        for u,v in xs:
            if u in d:
                d[u].append(v)
            else:
                d[u] = [ v ];
        return d
    chain = itertools.chain
    
    # generate the files
    tpl = Template(os.path.join(GVars.binDir,globals.SimIntToStrTemplate))
    tpl["values"] = vars
    tpl["keys"] = keys
    tpl["cases"] = [ 'case(%s); str="%s"' % (k,v) for k,v in zip(keys,vars) ]
    tpl.generate(os.path.join(GVars.flashHomeDir,GVars.objectDir,globals.SimIntToStrFilename))
    del tpl
    tpl = Template(os.path.join(GVars.binDir,globals.SimStrToIntTemplate))
    tpl["values"] = vars
    tpl["keys"] = keys
    tpl["select_key_from_strlwr_and_map"] = ['    '*tab_txt[0] + tab_txt[1] for tab_txt in chain( \
            [ (0,"select case(strlwr)") ], \
            chain(*list(map( \
                (lambda v_ks: (lambda v,ks: chain( \
                    [ (0,'case("%s")' % v) ], \
                        [ (1,'select case(map)') ], \
                        [ (1,'case((%s)/MAPBLOCKSIZE); key = %s' % (k,k)) for k in ks ], \
                        [ (1,'end select') ] \
                ))(v_ks[0],v_ks[1])), \
                iter(partition(list(zip(vars, keys))).items()) \
            ))), \
            [ (0,'end select') ] \
        )]
    tpl.generate(os.path.join(GVars.flashHomeDir,GVars.objectDir,globals.SimStrToIntFilename))
    del tpl
    tpl = Template(os.path.join(GVars.binDir,globals.SimParticlesVarTemplate))
    tpl["partkeys"] = part_keys
    tpl["varkeys"] = var_keys
    tpl["vartypes"] = var_types
    tpl.generate(os.path.join(GVars.flashHomeDir,GVars.objectDir,globals.SimParticlesVarFilename))

    # now for renormGroup code
    tpl = Template(os.path.join(GVars.binDir,globals.RenormGroupTemplate))
    it = list(configInfo['massscalars_map'].items())
    tpl["mscalars"] = [x.upper()+"_MSCALAR" for (x,y) in it]
    tpl["groups"] = [y for (x,y) in it]
    # ideally the group_names formatting should be done in the template
    # but I did not build a way to escape the ! in the list specification
    # So this is a hack around the template scheme of things
    tpl["group_names"] = " \n   !! ".join([ "%s -> %d" % (x,y) for (x,y) in list(configInfo["massscalars_group_map"].items())])
    tpl.generate(os.path.join(GVars.flashHomeDir,GVars.objectDir,globals.RenormGroupFilename))

    # now for variable type code
    tpl = Template(os.path.join(GVars.binDir,globals.VarnameTypeTemplate))
    tpl["varnames"] = [ "%s_VAR" % x.upper() for x in configInfo["variable"] ]
    tpl["vartypes"] = [ "VARTYPE_%s" % x for x in configInfo["var_types"] ]
    tpl.generate(os.path.join(GVars.flashHomeDir,GVars.objectDir,globals.VarnameTypeFilename))


    #We are adding a file which contains information about all particle types.
    #If we have not included the particles unit then we will have a value of 0
    #for nparticletypes - in this case we do not create the file!
    if (configInfo['nparticletypes'] > 0):
        tpl = Template(os.path.join(GVars.binDir,globals.SimParticleTypeTemplate))

        #We can slide in alternative particle methods by honouring the
        #particlesmethod command.
        for particleType in configInfo['particletype']:
            if particleType in GVars.particleMethods:
                configInfoIndex = configInfo['particletype'].index(particleType)
                overwriteData = GVars.particleMethods.get(particleType)

                print("NOTE: particlemethods option given on command line!")
                print("  Editing particleType:", particleType)
                for (name,value) in overwriteData:
                    if (name == "INIT"):
                        print("  Init method was:", configInfo['initmethod'][configInfoIndex], "now:", value)
                        configInfo['initmethod'][configInfoIndex] = value
                    elif (name == "MAP"):
                        print("  Map method was:", configInfo['mapmethod'][configInfoIndex], "now:", value)
                        configInfo['mapmethod'][configInfoIndex] = value
                    elif (name == "ADV"):
                        print("  adv method was:", configInfo['advmethod'][configInfoIndex], "now:", value)
                        configInfo['advmethod'][configInfoIndex] = value
                    else:
                        print("  Ignoring unknown option:", name)
        
        tpl["particleInitVect"] = configInfo['initmethod']
        tpl["particleMapVect"] = configInfo['mapmethod']
        tpl["particleAdvVect"] = configInfo['advmethod']
        tpl.generate(os.path.join(GVars.flashHomeDir,GVars.objectDir,globals.SimParticleTypeFilename))
    


    #Add a file to select Eos_map roles from the various FLASH data structures.
    tpl = Template(os.path.join(GVars.binDir,globals.EosMapTemplate))

    #Create a dictionary for each of the FLASH data structures.
    dEosMap = {}
    dEosMap["_VAR"] = makeEosVarDict()
    dEosMap["_FACE_VAR"] = makeEosVarDict()
    dEosMap["_SCRATCH_GRID_VAR"] = makeEosVarDict()
    dEosMap["_SCRATCH_CENTER_VAR"] = makeEosVarDict()
    dEosMap["_SCRATCH_FACEX_VAR"] = makeEosVarDict()
    dEosMap["_SCRATCH_FACEY_VAR"] = makeEosVarDict()
    dEosMap["_SCRATCH_FACEZ_VAR"] = makeEosVarDict()
    dEosMap["_MULTIFLUID"] = makeEosVarDict()

    #EOS variables are associated with the following KEYWORDS.
    unkType_VAR = list(zip(configInfo['variable'], 
                      configInfo['eosmapin_unkvars'],
                      configInfo['eosmapout_unkvars']))
    unkType_MSCALAR = list(zip(configInfo['massscalars'], 
                          configInfo['eosmapin_ms'],
                          configInfo['eosmapout_ms']))
    unkType_FACE = list(zip(configInfo['facevar'], 
                       configInfo['eosmapin_facevars'],
                       configInfo['eosmapout_facevars']))
    unkType_SCRATCH = list(zip(configInfo['scratchvar'], 
                          configInfo['eosmapin_scratchvars'],
                          configInfo['eosmapout_scratchvars']))
    unkType_SCRATCHCENTER = list(zip(configInfo['scratchcentervar'], 
                          configInfo['eosmapin_scratchcentervars'],
                          configInfo['eosmapout_scratchcentervars']))
    unkType_SCRATCHFACEX = list(zip(configInfo['scratchfacexvar'], 
                          configInfo['eosmapin_scratchfacexvars'],
                          configInfo['eosmapout_scratchfacexvars']))
    unkType_SCRATCHFACEY = list(zip(configInfo['scratchfaceyvar'], 
                          configInfo['eosmapin_scratchfaceyvars'],
                          configInfo['eosmapout_scratchfaceyvars']))
    unkType_SCRATCHFACEZ = list(zip(configInfo['scratchfacezvar'], 
                          configInfo['eosmapin_scratchfacezvars'],
                          configInfo['eosmapout_scratchfacezvars']))
    unkType_MF = list(zip(configInfo['multifluid'], 
                      configInfo['eosmapin_multifluid'],
                      configInfo['eosmapout_multifluid']))

    #Use KEYWORD data to fill the values in the appropriate dictionary.
    associateEosVars(dEosMap["_VAR"], 
                     unkType_VAR, "_VAR")
    associateEosVars(dEosMap["_VAR"], 
                     unkType_MSCALAR, "_MSCALAR")
    associateEosVars(dEosMap["_FACE_VAR"], 
                     unkType_FACE, "_FACE_VAR")
    associateEosVars(dEosMap["_SCRATCH_GRID_VAR"], 
                     unkType_SCRATCH, "_SCRATCH_GRID_VAR")
    associateEosVars(dEosMap["_SCRATCH_CENTER_VAR"], 
                     unkType_SCRATCHCENTER, "_SCRATCH_CENTER_VAR")
    associateEosVars(dEosMap["_SCRATCH_FACEX_VAR"], 
                     unkType_SCRATCHFACEX, "_SCRATCH_FACEX_VAR")
    associateEosVars(dEosMap["_SCRATCH_FACEY_VAR"], 
                     unkType_SCRATCHFACEY, "_SCRATCH_FACEY_VAR")
    associateEosVars(dEosMap["_SCRATCH_FACEZ_VAR"], 
                     unkType_SCRATCHFACEZ, "_SCRATCH_FACEZ_VAR")
    associateEosVars(dEosMap["_VAR"], 
                     unkType_MF, "MF_", mfType='MF')

    #Generate Fortran code to populate data structures named
    #eos_unk, eos_face, eos_scratch in eos_variableMap.F90:
    tpl["eos_unk"] = makeEosPrintableString(dEosMap["_VAR"],
                                            "eosmap_unk")
    tpl["eos_face"] = makeEosPrintableString(dEosMap["_FACE_VAR"],
                                             "eosmap_face")
    tpl["eos_scratch"] = makeEosPrintableString(dEosMap["_SCRATCH_GRID_VAR"],
                                                "eosmap_scratch")
    tpl["eos_scratch_ctr"] = makeEosPrintableString(dEosMap["_SCRATCH_CENTER_VAR"],
                                                "eosmap_scratch_ctr")
    tpl["eos_scratch_facexvar"] = makeEosPrintableString(dEosMap["_SCRATCH_FACEX_VAR"],
                                                "eosmap_scratch_facexvar")
    tpl["eos_scratch_faceyvar"] = makeEosPrintableString(dEosMap["_SCRATCH_FACEY_VAR"],
                                                "eosmap_scratch_faceyvar")
    tpl["eos_scratch_facezvar"] = makeEosPrintableString(dEosMap["_SCRATCH_FACEZ_VAR"],
                                                "eosmap_scratch_facezvar")
    # tpl["eos_multifluid"] = makeEosPrintableString(dEosMap["_MULTIFLUID"],"eosmap_multifluid")

    #Get length of an EOS list.  NOTE: All 3 lists have the same length.
    #We subtract 2 because our lists contains 2 printed comments.
    #We divide by 2 because the single list contains IN and OUT.
    tpl["len_eos_lists"] = int((len(tpl["eos_unk"])-2)/2)
    tpl.generate(os.path.join(GVars.flashHomeDir,GVars.objectDir,globals.EosMapFilename))
    del tpl


def generateCMakeFiles(configInfo,rpInfo):

    libraries = []
    libTargs  = []
    for lib in configInfo['LIBTARG'].keys():
        for targ in configInfo['LIBTARG'][lib]:
            if targ != None and (targ not in libTargs): libTargs.append(targ)
        # [libTargs.append(targ) for targ in configInfo['LIBTARG'][lib]]
    for lib,args in configInfo['libConfigInfo'].libOrder: libraries.append('%s'%lib.upper())
    findLibraries = libraries
    flagRedirect = setRedirectFlags('site.cmake', 'DIR', 
                                    configInfo['libConfigInfo'], cmake=True)
    taumakefile= ''
    pdbvar = ''
    pdbrule = ''
    taumakeline = ''
    tauinserts = ''

    cDefines = " ".join(GVars.defines)
    fDefines = ' '.join(["$(MDEFS)" + item for item in GVars.defines])
    # pass -D defines from setup into cmake and add some handy paths
    with open('defines.cmake','w') as fid:
        fid.write('set(FLASH_HOME_DIR %s)\n' % GVars.flashHomeDir)
        for cdef in GVars.defines:
           fid.write('add_compile_definitions(%s)\n' % cdef.replace('-D','')) 
    genCMakeObjects()


    pymakefiles = glob.glob(os.path.join(GVars.flashHomeDir,GVars.objectDir,'pyMakefile.*'))
    pymakefiles.sort()
    includeList = "    ".join(["include(%s)\n" % file for file in pymakefiles])
    ", ".join(pymakefiles)


    # data files that we want to link into the build directory
    datafiles = []
    copyFiles = ['flash.par']
    linkFiles = []
    flashFiles = []
    if GVars.pyflash:
        copyFiles.extend(('flashPar.py',))
        flashFiles.extend(('FlashH.py','Simulation_base.py', 'parm.py',
                                        'constantsH.py'))
        linkFiles.extend(('pySimulation.py',))
    for file in configInfo['DATAFILES']:
        if '.tpl' not in file : linkFiles.append(os.path.basename(file))
    datafiles.append("file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/flash/pyFlash4)\n")
    for file in flashFiles:
        datafiles.append("execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${CMAKE_SOURCE_DIR}/source/%s flash/%s)\n" % (file, file))
    datafiles.append('if (NOT DEFINED PAR_COPIED)\n  set(PAR_COPIED ON CACHE BOOL "parfile has already been copied")\n')
    for file in copyFiles:
        datafiles.append("  execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${CMAKE_SOURCE_DIR}/source/%s %s)\n" % (file, file))
    datafiles.append("endif()\n")
    for file in linkFiles:
        datafiles.append("execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ${CMAKE_SOURCE_DIR}/source/%s %s)\n" % (file, file))

    datafiles.append('set(RUNFILES "%s")\n' % ";".join(linkFiles+copyFiles))
    datafiles.append('set(FLASHFILES "%s")\n' % ";".join(flashFiles))

        

    
    tname = 'CMakeLists.txt.tpl'
    tpl = Template(os.path.join(GVars.binDir,tname))
    tpl["flashHomeDir"] = GVars.flashHomeDir
    tpl["flagRedirect"] = flagRedirect
    tpl["libTargs"] = "  ".join(libTargs)
    tpl["findLibraries"] = findLibraries
    tpl["includeList"] = includeList
    tpl['datafiles'] = ''.join(datafiles)
    if GVars.cppAPI:
        tpl['flashmain'] = 'Flash_cpp.cxx'
    else:
        tpl['flashmain'] = 'Flash.F90'
    tpl.generate('CMakeLists.txt')


def generateHypreInit():
    setupVarDict = GVars.setupVars.getdict()
    tpl = Template(os.path.join(GVars.binDir,globals.HypreInitTemplate))
    if 'uHypreSys' in setupVarDict.keys() :
        hypreSolutions = []
        # systems is declared in Grid/GridSolvers/HYPRE/Unified/Config
        solutionInit = []
        with open(os.path.join(GVars.binDir,'hypreInitParms.tpl')) as fid:
            for line in fid: solutionInit.append(line)
        # pdes = setupVarDict['pdes']
        # iVars = setupVarDict['solniVars']
        rpSystems = setupVarDict['uHypreSys']
        for systm, hyp in rpSystems.items():
            # initMatrix
            # nVars
            ivar = hyp.iVar
            for line in solutionInit[0:]:
                subs =  (systm,)*line.count('%s') + (ivar,)*line.count('%d')
                hypreSolutions.append(line % subs)

        tpl['hypreSolutions'] = ''.join(hypreSolutions)

    else:
        tpl['hypreSolutions'] = ''

    tpl.generate('gr_uhypreInit.F90')




def generateMakefile(configInfo, machDir):
    flagRedirect = setRedirectFlags('Makefile.h', GVars.buildFlag, 
                                    configInfo['libConfigInfo'])
    taumakefile= ''
    pdbvar = ''
    pdbrule = ''
    taumakeline = ''
    tauinserts = ''
    
    cDefines = " ".join(GVars.defines)
    fDefines = ' '.join(["$(MDEFS)" + item for item in GVars.defines])


    setupVarDict = GVars.setupVars.getdict()
    usecuda = 0
    if ("CUDA" in setupVarDict.keys()): usecuda = setupVarDict["CUDA"]
    threadKeysFound = [x for x in list(setupVarDict.keys())
                       if x in ["threadBlockList","threadWithinBlock","threadRayTrace","threadProtonTrace"]]
    useopenmp = 0
    for key in threadKeysFound:
        #Set USEOPENMP = 1 in Makefile if at least one thread setup variable is True.
        if isinstance(setupVarDict[key],bool) and setupVarDict[key]:
            useopenmp = 1
            break

    if GVars.build_tau:
        shutil.copyfile(os.path.join(GVars.tauDir,'select.tau'),
                        os.path.join(GVars.flashHomeDir,GVars.objectDir,'select.tau'))
        taumakefile = GVars.build_tau
        taumakeline="TAU_MAKEFILE="+GVars.build_tau
        tauinserts = """
TAU_OPTIONS='-optPreProcess -optVerbose -optTauSelectFile=./select.tau -optPdtGnuFortranParser'

FCOMP=tau_f90.sh -tau_makefile=$(TAU_MAKEFILE) -tau_options=$(TAU_OPTIONS)
LINK=tau_f90.sh -tau_makefile=$(TAU_MAKEFILE) -tau_options=$(TAU_OPTIONS)
CCOMP=tau_cc.sh -tau_makefile=$(TAU_MAKEFILE) -tau_options=$(TAU_OPTIONS)
CPPCOMP=tau_cxx.sh -tau_makefile=$(TAU_MAKEFILE) -tau_options=$(TAU_OPTIONS)"""
                                                    
    makefiles = glob.glob('Makefile.*')
    # pymakefiles = glob.glob('pyMakefile.*')
    #FIXME remove this once all those makefile dependencies are fixed.
    makefiles.sort()
    ", ".join(makefiles)
    # pymakefiles.sort()
    # ", ".join(pymakefiles)

    try:
       makefiles.remove('Makefile.h')
    except ValueError:
       pass  # if not found dont bother 
    includeList = "".join(["include %s\n"%file for file in makefiles])
    includeMacros = "".join(["\n       $(%s) \\" % os.path.splitext(file)[1][1:] for file in makefiles])

    # pyincludeList = "".join(["include %s\n"%file for file in pymakefiles])
    # pyincludeMacros = "".join(["\n       $(%s) \\" % os.path.splitext(file)[1][1:] for file in pymakefiles])

    makedisplay = GVars.makedisplay
    indexReorder= 0
    if GVars.indexReorder: indexReorder = 1
    if strictlyCaseSensitiveFilenames():
        dependFlags = '--generateINTERMEDIATElines'
    else:
        dependFlags = ''
    tpl = Template(os.path.join(GVars.binDir,globals.MakefileTemplate))
    tpl.update(locals())
    tpl.generate('Makefile')

###########################

def generateBuildstampGenerator():
    OUTFILE = os.path.join(GVars.flashHomeDir,GVars.objectDir,globals.BuildStampGenFilename)
    tname = os.path.join(GVars.binDir,globals.BuildStampTemplate)

    tpl = Template(tname)
    tpl["date"] = time.asctime(time.localtime(time.time()))
    tpl["uname"] = os.uname()
    tpl.generate(OUTFILE)
    os.chmod(OUTFILE, 0o744)

################################################# Internally called code

def setRedirectFlags(makefile, buildFlag, libConfigInfo, cmake=False):
    """
    fIXME: proper documentation
    
    If the Makefile.h uses the mechanism but hasn't defined it for the given
    buildFlag (i.e., it has FFLAGS_OPT but not FFLAGS_TEST) we default to _OPT
    for whatever compilers are missing the right flag. If even that is missing
    we look for just plain FFLAGS (without any _OPT)

    Also, we have added support for "internal" libraries. If a LIBRARY
    requirement is not found in Makefile.h, then the directory
    flashHomeDir/lib/name/object is searched, where name is the name of
    the LIBRARY as specified in the Config file. If that directory exists and
    contains a file named libname.a, then Makefile has that info added to
    its LIB macro. Otherwise, setup attempts to execute a file called build.csh
    in a directory flashHomeDir/lib/name/source. This file contains commands
    for building the library and placing the library libname.a in the
    lib/name/object dir.

    Some further things to consider are adding support for multiple libraries
    within a lib directory and specifying any library dependencies.
    """

    #Find all macros defined in makefile
    if not os.path.isfile(makefile): 
       text = ''
       makefilename = ""
    else: 
       text = open(makefile).read()
       makefilename = os.path.abspath(makefile)
    if cmake:
        ro = re.compile("^ *set\(([A-Za-z0-9_]+)_DIR *.*\)",re.M)
    else:
        ro = re.compile("^ *([A-Za-z0-9_]+) *=",re.M)
    Makefile_macros = ro.findall(text)

    libConfigInfo.setMacros(Makefile_macros) # inform our libConfig class about the macros

    newDef = {}    
    for compiler in globals.COMPILERS:
        newDef[compiler] = ['$(%s)'%compiler]
        for macro in [ '%s_%s'%(compiler,buildFlag), 
                       '%s_%s'%(compiler,globals.DEFLTFLAG)]:
            if macro in Makefile_macros:
                newDef[compiler] = ['$(%s)'%macro]
                break
            
    #process the libraries 
    cmake_macros = []
    for lib,args in libConfigInfo.libOrder:
        GVars.out.push()
        if cmake:
            libFlags = {'DIR' : lib.upper()+'_DIR'}
            # if (lib.upper() not in Makefile_macros ): 
                # GVars.out.put('ERROR: A Config in your simulation requires the %s library\n'\
                #               'but I cannot find any info about it. ' % lib,globals.ERROR)
                # GVars.out.put('If you want CMAKE to find that library without any hints set a variable '\
                #               '%s_DIR in your site.cmake and make it empty' \
                #                % lib.upper(),globals.ERROR)
                # raise SetupError("Error getting info for library %s" % lib)
            cmake_macros.append("%s" %lib.upper())
        else:
            libFlags = libConfigInfo.getLibFlags(lib, buildFlag=buildFlag,
                                   args=args, makefilename=makefilename)
            if (not libFlags or "LIB" not in libFlags):
                #and not cmake:
                GVars.out.put('ERROR: A Config in your simulation requires the %s library\n'\
                              'but I cannot find any info about it. ' % lib,globals.ERROR)

                if not args:
                    GVars.out.put('If you automatically link in that library, create a variable '\
                                  'LIB_%s in your Makefile.h and make it empty' \
                                   % lib.upper(),globals.ERROR)
                else:
                    GVars.out.put('Your Makefile.h is missing a required variable for library %s '\
                                  'and argument %s.  It may be LIB_%s or LIB_%s, but it could be '\
                                  'something else: see lib/ directory code for the library name' \
                                   % (lib,args,lib.upper(),args.upper()),globals.ERROR)
                raise SetupError("Error getting info for library %s" % lib)
            # the fact that we prepend (not append) and the specific order of the libraries
            # should ensure that the ordering here is correct
        for key,val in list(libFlags.items()): 
            if key in newDef: newDef[key].insert(1,val)
        GVars.out.pop()
            
    outList = []
    if cmake:
        for compiler, flag in globals.CMAKE_COMPILERS.items():
            compMacro = 'set(CMAKE_%s_FLAGS "${%s}' % (compiler, flag) 
            for macro in cmake_macros:
                compMacro = compMacro + " ${%s_%s}" % (flag,macro)
            compMacro += '")\n'
            outList.append(compMacro)
        return "".join(outList)
        
    # if cmake:
    for compiler in list(newDef.keys()):
        if (len(newDef[compiler])==1) and \
           (newDef[compiler][0]=='$(%s)'%compiler): continue
        macros = newDef[compiler]
        #want "main" macros like LIB_OPT to be at the end of the line
        macros = macros[1:]+[macros[0]]
        outList.append('%s := %s\n' % (compiler, " ".join(macros)))

    return "".join(outList)

