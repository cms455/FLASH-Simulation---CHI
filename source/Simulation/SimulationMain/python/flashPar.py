# this setup is used by the tools/scripts/pyFlash/pyDocs.py utility for generating the
# API documentation for pyFlash
def setupArgs():
    args = [
            "-auto",
            "+python",
            "-objdir=pyDocs"
            ]
    return args
