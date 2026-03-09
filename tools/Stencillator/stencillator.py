#!/usr/bin/env python2.7

import numpy as np
from numpy import ma
import curses
import curses.panel
from curses import wrapper
import io
import sys
import re
from math import sin,cos,tan,pi

NL = 3                          # cells to the left
NC = 3                          # cells in central column
NCELLS = NL+NC
NBASIS = NCELLS

n = None

xclen=44
yclen=174

BLAB = False
POINTWISE = True
XOFFS = .5
YOFFS = .5

alpha = 0.25*pi

condno = 0


def gg(x,hdx):                  # Avg value of x**2 between x-hdx and x+hdx
    return x*x + hdx*hdx/3.0
def ggg(x,hdx):                  # Avg value of x**3 between x-hdx and x+hdx
    return x*x*x + hdx*hdx*x

def f1(x,y,hdx): return 1
def fy(x,y,hdx): return y
def fx(x,y,hdx): return x
def fxy(x,y,hdx): return x*y

if POINTWISE:                   # assume that cell values are taken at cell CENTER POINTS
    def fyy(x,y,hdx): return y*y
    def fxyy(x,y,hdx): return x*y*y

    def fxx(x,y,hdx): return x*x
    def fyyy(x,y,hdx): return y*y*y

    def fxyyy(x,y,hdx): return x*y*y*y

    def fxxy(x,y,hdx):  return x*x*y
    def fxxyy(x,y,hdx): return x*x*y*y

else:                           # assume that cell values are cell AVERAGES

    def fyy(x,y,hdx): return gg(y,hdx) # Yes, use hdx for y, too - cells are assumed square.
    def fxyy(x,y,hdx): return x*gg(y,hdx)

    def fxx(x,y,hdx): return gg(x,hdx)
    def fyyy(x,y,hdx): return ggg(y,hdx)

    def fxyyy(x,y,hdx): return x*ggg(y,hdx)

    def fxxy(x,y,hdx):  return gg(x,hdx)*y
    def fxxyy(x,y,hdx): return gg(x,hdx)*gg(y,hdx)


funcarr = (f1,fx,fy,fxy,fyy,fxyy)
Dyb     = (0 ,0 ,1 ,0  ,1  ,0)

# print ("funcarr = %s" % funcarr)   ! does not print this way

xx=[ -0.5 , -0.5 , -0.5 ,  0.5 ,  0.5 ,  0.5 ]
yy=[ -0.5 ,  0.5 ,  1.5 , -0.5 ,  0.5 ,  1.5 ]
#xi = np.array([ -0.5 , -0.5 , -0.5 ,  0.5 ,  0.5 ,  0.5 ])
xi = np.array(xx)
yi = np.array(yy)
print ("xi=%s" % xi)
print ("yi=%s" % yi)

# Here is the default B matrix for a uniform region of the Grid (POINTWISE):
B = np.array([[ 1 , -1./2 , -1./2 ,  1./4 ,  1./4 , -1./8 ],
              [ 1 , -1./2 ,  1./2 , -1./4 ,  1./4 , -1./8 ],
              [ 1 , -1./2 ,  3./2 , -3./4 ,  9./4 , -9./8 ],
              [ 1 ,  1./2 , -1./2 , -1./4 ,  1./4 ,  1./8 ],
              [ 1 ,  1./2 ,  1./2 ,  1./4 ,  1./4 ,  1./8 ],
              [ 1 ,  1./2 ,  3./2 ,  3./4 ,  9./4 ,  9./8 ]
              ])
print ("Default B=\n%s" % B)

def process(stdscr,xx,yy,case,funcarr,funcastr,Dyb,fval):
    nbasis = len(funcarr)
    ncells = len(xx)
    xi = np.array(xx)
    yi = np.array(yy)
#    stdscr = curses.initscr()
    curses.start_color()
    curses.use_default_colors()
    if (BLAB): print ("xi=%s" % xi)
    if (BLAB): print ("yi=%s" % yi)

    B = np.empty([ncells,nbasis])

    for i in range(ncells):
        pointi = (xi[i],yi[i])
        hdx = abs(xi[i])       # half cell width
        for j in range(nbasis):
            bj = funcarr[j]
#            B[i,j] = bj(pointi[0]-XOFFS,pointi[1]-YOFFS,hdx)
            B[i,j] = bj(pointi[0]-XOFFS,pointi[1]-YOFFS,0.5)

    if (BLAB):
        curses.endwin()
    if (BLAB): print ("ncells=%s, nbasis=%s" % (ncells,nbasis))
    if (BLAB): print ("B=\n%s !!!!!!!!!!!!!!!!!!!!!!!" % B)
    rank   = np.linalg.matrix_rank(B)
    if (BLAB): print ("rank  =%s" % rank  )
    global condno
    condno = np.linalg.cond(B)
    if (BLAB): print ("condno=%s" % condno)
    if (ncells==nbasis):
        det    = np.linalg.det(B)
        if (BLAB): print ("det   =%s" % det   )
        slogdet = np.linalg.slogdet(B)
        if (BLAB): print ("slogdet=", slogdet)



    BB = B
    Binv = np.linalg.pinv(B)
    if (BLAB): print ("Binv=\n%s"% Binv)
    if (fval):
        for i in range(ncells):
            if (fval[i] != None):
                Binv[:,i] = fval[i]
#                fff = 1./0.

    if (BLAB): print ("Binv (modified)=\n%s"% Binv)

    
    reB = Binv = np.linalg.pinv(Binv)
    if (BLAB): print ("reB (reestablised)=\n%s"% reB)

    if (fval):
        for i in range(ncells):
            if (fval[i] != None):
                reB[i,:] = 0
#                fff = 1./0.

    if (BLAB): print ("reB (modified)=\n%s"% reB)

    bb = BB.transpose()

    if (BLAB): print ("Dyb (before modif)=",Dyb)

    Dyb_corr = np.zeros(ncells)
    if (fval):
        for i in range(ncells):
            if (fval[i] != None):
                Dyb_corr[i] = fval[i]
    
    if (BLAB): print ("Dyb _corr_=",Dyb_corr)
    if (BLAB): print ("Dyb _corr_ transformed=",bb.dot(Dyb_corr))

    Dyb_reduced = Dyb - bb.dot(Dyb_corr)

    if (BLAB): print ("Dyb (reduced)=",Dyb_reduced)

    if (BLAB): print ("Dyb_reduced (right before solve)=%s" % Dyb_reduced)


    if (fval):
        for i in range(ncells):
            if (fval[i] != None):
#                bb[:,i] = 0.1*bb[:,i] # To zero or not to zero?
                pass

    removeCol = np.zeros(ncells)
    removeCol = np.zeros_like(bb)
    if (fval):
        for i in range(ncells):
            if (fval[i] != None):
                removeCol[:,i] = 1

    bb_masked = ma.array(bb,mask=removeCol)

    if (BLAB): print ("bb_masked (before masking)=\n%s"% repr(bb_masked))

    bb_reducedShape = ma.compress_cols(bb_masked)


    if (BLAB): print ("bb_reducedShape (after masking)=\n%s"% repr(bb_reducedShape))


    if (BLAB): print ("bb  (right before solve)=\n%s"% bb_reducedShape)


    try:
        sred = np.linalg.solve(bb_reducedShape,Dyb_reduced)
        solveOk = True
    except np.linalg.linalg.LinAlgError:
        sys.stdout.flush()
        sred,residuals,lstsqRank,singVal = np.linalg.lstsq(bb_reducedShape,Dyb_reduced,rcond=None)
        sys.stdout.flush()
        print ("s=%s (solve FAILED, USED lstsq!)" % sred)
        solveOk = False

    s = np.zeros(ncells)
    j = 0
    for i in range(ncells):
        if not fval or (fval[i] == None):
            s[i] = sred[j]
            j = j+1

    s = s + Dyb_corr

    if (BLAB): print ("Gegentest: RHS Dyb is %s" % repr(Dyb))
    if (BLAB): print ("Gegentest: bb * s is %s"% bb.dot(s))

    

#    Db_ = np.array([0,0,1,0,1,0]).transpose()
    Db_ = np.array(Dyb).transpose() #  not really needed
#    if (BLAB): print ("Db_=%s" % Db_)


#    io.IOBase.flush(io.STDOUT)
    sys.stdout.flush()

    xclen=min(max(8,curses.LINES),31)
    yclen=min(max(80,curses.COLS-2),236)

    dxcdx = xclen / 3.
    dycdy = yclen / 5.

    xoff = -1.4
    yoff = -1.2
    xoff = -2.5
    yoff = -2
    xci = (xi - xoff) * dxcdx
    yci = (yi - yoff) * dycdy

    hdxi = 0.5 * dxcdx
    hdyi = 0.5 * dycdy

    curses.noecho()
#    curses.cbreak()
    stdscr.keypad(True)

    stdscr.clear()
    stdscr.addstr(1,10,"Case %s (Press any key to continue)   " % case)
    stdscr.addstr(" %s" % funcastr)
    stdscr.refresh()
#     if (condno > 1000 or rank != nbasis or not solveOk):
#         stdscr.addstr(1,10,"Case %s (Press any key to continue)" % (case))
#         stdscr.addstr(" condno=%s " % (condno),curses.A_BLINK+curses.A_BOLD)
#         stdscr.refresh()
#         stdscr.getch()


    for i in range(ncells):
#        stdscr.addstr(i,i,'xci:%s,yci:%s' % (int(xci[i]),int(yci[i])) )
        if (abs(xi[i])<0.25):
            hdxi = dxcdx
            hdyi = dycdy  # sic
            dxi =  2 * dxcdx
            dyi =  2 * dycdy  # sic
        elif (xi[i]>1.1):
            hxdxi = 0.5 * dxcdx
            hxdxi = 0.5 * dycdy
            dxi   =       dxcdx
            dyi   =       dycdy
        else:
            hdxi = abs(xi[i]) * dxcdx
            hdyi = abs(xi[i]) * dycdy  # sic
            dxi =  2*abs(xi[i]) * dxcdx
            dyi =  2*abs(xi[i]) * dycdy  # sic
        if (ncells>1 and i>-1):
#            (ulxci,ulyci) = (xci[i],yci[i]) + (-hdxi, hdyi)
            # ulxci = xci[i] - hdxi ; ulyci = yci[i] + hdyi
            # stdscr.addch(int(ulxci),int(ulyci),curses.ACS_URCORNER)
            # llxci = xci[i] - hdxi ; llyci = yci[i] - hdyi
            # stdscr.addch(int(llxci),int(llyci),curses.ACS_ULCORNER)
            # urxci = xci[i] + hdxi ; uryci = yci[i] + hdyi
            # stdscr.addch(int(urxci),int(uryci),curses.ACS_LRCORNER)
            # lrxci = xci[i] + hdxi ; lryci = yci[i] - hdyi
            # stdscr.addch(int(lrxci),int(lryci),curses.ACS_LLCORNER)
            llxci = xci[i] - hdxi ; llyci = yci[i] - hdyi
            iwin = curses.newwin(int(dxi),int(dyi),int(llxci),int(llyci))
            mypan = iwin # curses.panel.new_panel(iwin)
#            mypan = curses.newpad(int(dxi),int(dyi))
#            mypan.addstr(1,10,"Case %s" % case)
            if (xi[i]==0.5 and yi[i]==0.5):
                mypan.box(124,61) # '|' and '='
            else:
                mypan.border()
#            mypan.addstr(int(hdxi),int(hdyi),'X %+6.3f' % s[i])
#            mypan.addstr(int(hdxi),int(hdyi)-3,'%7.4f' % s[i])
            try:
                cattr = 0
                if (s[i] < 0):
                    bg = curses.pair_content(0)[1]
                    curses.init_pair(1, curses.COLOR_RED, bg)
                    cattr = curses.color_pair(1)
                if (abs(s[i])>=0.1): cattr = cattr + curses.A_BOLD
                if fval and (fval[i] != None):
                    bg = curses.pair_content(0)[1]
                    curses.init_pair(2, curses.COLOR_GREEN, bg)
                    cattr = curses.color_pair(2)
                if (cattr==0):
                    mypan.addstr(int(hdxi),int(hdyi)-3,'{:< 9.6}'.format(s[i]))
                else:
                    mypan.addstr(int(hdxi),int(hdyi)-3,'{:< 9.6}'.format(s[i]),cattr)
            except:
                print (s)
                mypan.addstr(int(hdxi),int(hdyi),'%9.6s' % s[i])

#            mypan.refresh(0,0,0,0,20,20)#mypan.refresh(0,0,0,0,20,20)
#            mypan.getch()

            ulxci = 0                    ; ulyci = min(2*hdyi,dyi-1)
            mypan.addch(int(ulxci),int(ulyci),curses.ACS_URCORNER)
#            mypan.getch()

            llxci = 0                    ; llyci = 0                   
            mypan.addch(int(llxci),int(llyci),curses.ACS_ULCORNER)
#            mypan.getch()
            mypan.refresh()

            urxci = min(2*hdxi,dxi-1)          ; uryci = min(2*hdyi,dyi-2)
            mypan.addch(int(urxci),int(uryci),curses.ACS_LRCORNER)
#            mypan.getch()
            lrxci = min(2*hdxi,dxi-1)          ; lryci = 0
            mypan.addch(int(lrxci),int(lryci),curses.ACS_LLCORNER)
#            mypan.getch()
#            mypan.addstr(int(hdxi),int(hdyi),'X %6.2f' % s[i])

#            mypan.refresh()

        else:
            stdscr.addstr(int(xci[i]),int(yci[i]),'X %s' % s[i])


    stdscr.addstr(1,10,"Case %s (Press any key to continue)   " % (case))
#    stdscr.addstr(" condno=%s " % (condno),curses.A_BLINK+curses.A_BOLD)
    stdscr.addstr(" %s" % funcastr)

    if (condno > 1000 or rank != nbasis or not solveOk):
#        stdscr.addstr(2,10,"Case %s" % (case))
        stdscr.addstr(2,10,"condno=%s " % (condno),curses.A_BLINK+curses.A_BOLD)
#       stdscr.refresh()
#       stdscr.getch()
    else:
#        stdscr.addstr(2,10,"Case %s" % (case))
        stdscr.addstr(2,10,"condno=%s " % (condno))
    stdscr.addstr("matrix rank: %s, matrix shape: %s " % (rank, np.shape(bb_reducedShape)) )
    if not solveOk:
        stdscr.addstr("LSTSQ " ,curses.A_BOLD)
        stdscr.addstr("residuals: %s, rank=%s, singular values: %s " % (residuals, lstsqRank, singVal))



#    stdscr.addstr(1,10,"Case %s (Press any key to continue)" % case)
#    stdscr.addstr(1,10,"Case %s (Press any key to continue) condno=%s " % (case, condno))
#    stdscr.refresh()

    stdscr.getch()


    if (BLAB): print ("""
    s = %s
    = 1/4 * %s
    = 1/6 * %s
    = 1/7 * %s
    = 1/63 * %s
    """ % (s,s*4,s*6,s*7,s*63))

    if (ncells != 6): return


    defaultS = np.array([-1./4, 0, 1./4, -1./4, 0, 1./4])
    if (BLAB): print ("""
    s = 1/4 * [-1,0,1,-1,0,1] + %s
    = 1/4 * [-1,0,1,-1,0,1] + 1/4 * %s
    = 1/4 * [-1,0,1,-1,0,1] + 1/6 * %s
    = 1/4 * [-1,0,1,-1,0,1] + 1/7 * %s
    = 1/4 * [-1,0,1,-1,0,1] + 1/63 * %s
    """ % ((s-defaultS),(s-defaultS)*4,(s-defaultS)*6,(s-defaultS)*7,(s-defaultS)*63))

    defaultU = np.array([0, -1./4, 1./4, 0, -1./4, 1./4])
    if (BLAB): print ("""
    s = 1/4 * [0,-1,1,0,-1,1] + %s
    = 1/4 * [0,-1,1,0,-1,1] + 1/4 * %s
    = 1/4 * [0,-1,1,0,-1,1] + 1/6 * %s
    = 1/4 * [0,-1,1,0,-1,1] + 1/7 * %s
    = 1/4 * [0,-1,1,0,-1,1] + 1/63 * %s
    """ % ((s-defaultU),(s-defaultU)*4,(s-defaultU)*6,(s-defaultU)*7,(s-defaultU)*63))



import fileinput

#for line in fileinput.input():
#  print ("line is %s." % line)

fxre = re.compile(r'(funcarr *= *[(][1a-z, ]*[)])')

def outerwrapped(stdscr):

#    for line in fileinput.input("stencils.inp"):
    for line in fileinput.input():
        print ("line is %s." % line)
        if (line[0:3]=='###'): break
        if (line[0]=='#'): continue
        if (len(line)<2): continue

        # Reestablish efault basis set:
        funcarr = (f1,fx,fy,fxy,fyy,fxyy)
        Dyb     = (0 ,0 ,1 ,0  ,1  ,0)
#xi = np.array([ -0.25 , -0.5 , -0.5 ,  1 ,  0.5 ,  0.5 ])
#yi = np.array([ -0.25 ,  0.5 ,  1.5 , -1 ,  0.5 ,  1.5 ])

#  xi = np.array([ -0.25 , -0.5 , -0.5 ,  0.25 ,  0.5 ,  0.5 ])
#  yi = np.array([ -0.25 ,  0.5 ,  1.5 , -0.25 ,  0.5 ,  1.5 ])

        sys.stdout.flush()
        fval = n
        exec (line)
        m = re.search(fxre,line)
        if m:
            funcastr = m.group(0)
            print (m.group(0))
        else:
            funcastr = 'funcarr = DEFAULT6'
        funcastr += ', Dyb=%s' % repr(Dyb)

#  process(xx,yy,case,Dyb)
        sys.stdout.flush()
        process(stdscr,xx,yy,case,funcarr,funcastr,Dyb,fval)

wrapper(outerwrapped)

