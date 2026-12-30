'**************************************************************
'*               Dynamic Complex Systems Analysis             *
'*                      by Claude Aflalo                      *
'*                  aflaloc@bgumail.bgu.ac.il                 *
'*                    Ben Gurion University                   *
'*                    Beer Sheva  -  Israel                   *
'**************************************************************

GOTO START

REM **** MODEL-SPECIFIC MODULES (STRINGS AND SUB's) ******

SUB Model()

  Mod0$ =  "Brussellator"
  Mod1$ =  "   A  ->  X ......... k1"
  Mod2$ =  "  X+B -> Y+W ........ k2"
  Mod3$ =  " 2X+Y -> 3X ......... k3"
  Mod4$ =  "   X  ->  W ......... k4"

  xpar$="A "
  ypar$="B "
  par1$="k1"
  par2$="k2"
  par3$="k3"
  par4$="k4"

  dxdt$ =  "dX/dt = k1*A -k2*B*X +k3*X^2*Y -k4*X"
  dydt$ =  "dY/dt =       k2*B*X -k3*X^2*Y      "
  ssx$="Xss = k1*A/k4": ssy$="Yss = k2*k4*B/(k1*k3*A)"
  axx$="axx=k2*B-k4": axy$="axy= k3*k1^2*A^2/k4^2"
  ayx$="ayx=-k2*B  ": ayy$="ayy=-k3*k1^2*A^2/k4^2"

END SUB

' ---------------------------------------------------------------

SUB Defaults()

  k1 = 1
  k2 = 1
  k3 = 1
  k4 = 1

  difx=1
  dify=4

  xparcross=2*sqr(difx*dify*k2/k3)*k4*k4/k1/(dify-difx):   ' optional
  yparcross=k1*k1*k3*xparcross*xparcross/(k2*k4*k4)+k4/k2: ' optional

  A = 1.5
  B = 4.1

END SUB

' ---------------------------------------------------------------

SUB Valid()

  vali=1

  REM **** All positive or null values for the parameters
  REM **** are valid in this model.

END SUB

' ---------------------------------------------------------------

SUB Par_Spec()

    if ((B=0 or A=0) and map=0)
      call "beep",3
      print
      print "The constant source "; par$;" was set to zero."
      print "One of the variables is not generated, thus"
      print "interaction between the variables"
      print "becomes irrelevant."
      print "We'll proceed with diffusion only."
      print
      call "wait", 8
      Kin_0()
    ENDIF

    if (mid$(par$,1,1)="k")
      call "beep",3
      print
      print "The rate constant "; par$;" was set to zero."
      print "The interaction between the variables"
      print "becomes impractical."
      print "We'll proceed with diffusion only"
      print
      call "wait", 8
      Kin_0()
    ENDIF

END SUB

' ---------------------------------------------------------------

SUB ID_par()

  xpar = A
  ypar = B
  par1 = k1
  par2 = k2
  par3 = k3
  par4 = k4

END SUB

' ---------------------------------------------------------------

SUB Par_ID()

  A  = xpar
  B  = ypar
  k1 = par1
  k2 = par2
  k3 = par3
  k4 = par4

END SUB

' ---------------------------------------------------------------

SUB Min_time(x0,y0)

REM | The characteristic INTERACTION time is that needed for x or y to
REM | DISAPPEAR in each relevant elementary step. For the homogeneous
REM | case, current homogeneous concentrations are used while else,
REM | the maximum concentrations are used (shortest time = worst case).
REM | The characteristic time for DIFFUSION is taken as that needed
REM | for the current total gradient divided by the (weighted) number of
REM | neighbors (4 to 8), to DISSIPATE.

    if (kin=1)
      tau2x = 1/k2/B
        if (tau2x < tmin)
          tmin = tau2x
          tm$="2 (X)"
          rcp%=100
          gcp%=100
          bcp%=100
        ENDIF
      tau3y = 1/k3/x0/x0
        if (tau3y < tmin)
          tmin = tau3y
          tm$="3 (Y)"
          rcp%=50
          gcp%=100
          bcp%=100
        ENDIF
      tau4x = 1/k4
        if (tau4x < tmin)
          tmin = tau4x
          tm$="4 (X)"
          rcp%=50
          gcp%=100
          bcp%=100
        ENDIF
    ENDIF

    if (dif=1 and stage$="main")
      taudx = 1/difx/4/(1+diagfac): ' loss/gain to average neighbor
        if (taudx < tmin)
          tmin = taudx
          tm$="dif X"
          rcp%=0
          gcp%=100
          bcp%=100
        ENDIF
      taudy = 1/dify/4/(1+diagfac)
        if (taudy < tmin)
          tmin = taudy
          tm$="dif Y"
          rcp%=100
          gcp%=100
          bcp%=50
        ENDIF
    ENDIF

    if (tmold$<>tm$ and n>1)
      call "beep",1
      msgbox "The fastest step has changed"
    ENDIF

  tmold$=tm$

END SUB

' ---------------------------------------------------------------

SUB Differ()

  idx=dt*(k1*A-k2*B*x+k3*x*x*y-k4*x)
  idy=dt*(k2*B*x-k3*x*x*y)

END SUB

' ---------------------------------------------------------------

 SUB SS_coef()

   ssx=k1*A/k4
   ssy=k2*k4*B/(k1*k3*A)

   axx=k2*B-k4
   axy= k3*k1*k1*A*A/(k4*k4)
   ayx=-k2*B
   ayy=-k3*k1*k1*A*A/(k4*k4)

   temporal_behavior()

   yparcrt = (k1*k1*k3*A*A)/(k2*k4*k4) + k4/k2

 END SUB

' ---------------------------------------------------------------

 SUB Space_stab()

   dr = difx/dify
   yparcrs = (dr*k3*k1*k1*A*A)/(k2*k4*k4) + 2*sqr(dr*k3/k4)*k1*A/k2 + k4/k2

 END SUB

REM **** END MODEL-SPECIFIC MODULES (SUB's) *******************

' ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

REM ***** PROGRAM STARTS **************************************

START:

randomize timer

Model()

   REM ******** SETUP DISPLAY ***********************

window 50,20,57,20:       ' ***** text window settings

REM ****** Default parameters values and flags ****

tor = 1 :                  ' ************************ torus
ini = 1 :                  ' ******************* initialize
tot = 1 :                  ' ******* display average values
kin=1
dif=1
res%=4

Defaults()
Valid()
ID_par()

     REM **** Calculate SS, coeff, temporal stability *********

SS_coef()

     REM ****** Calculate spatial stability *******************

Space_stab()
Spatial_behavior()

 REM **** Display model (text) and input parameters window (graphics)

Print_summary()
stage$="param"
accept%=0
Display_Param()
graphics button "",-1:                    '  Erase button

  if (dif=0 and kin=0)
    call "beep", 3
    msgbox "Static state, nothing occurs!"
    Print_summary()
    END
  ENDIF

dim r%(120)
dim g%(120)
dim b%(120)

colori%=125
Col_pal()

  if (kin=0)
    call "beep", 2
    msgbox "Simple diffusion, no reaction"
    Print_summary()
    GOTO MAIN
  ENDIF

   REM ******** Trajectory Settings ***************

stage$="traj"

cmax=2*int(ssx+ssy+1)
  if ssx < ssy then cmax=2.5*int(ssx+ssy+2)
kincmax=cmax

t0=timer
tmax=10*int(ssy/ssx+1)

factorconc=175/kincmax

nptraj=200:        ' number of points to sketch trajectory
tolerance=0.1:     ' ********* fraction of min time

dim tper(11)
dim xper(nptraj)
dim yper(nptraj)

Init_scr_traj()

x=ssx-0.1*ssx
y=ssy-0.1*ssy

Init_traj()

REM ******** Trajectory Action START ***************

ITERtraj:

Recalc_traj()

REM ******* Store sketch of trajectory

  if (per=2)
      if (m=0)
        m=m+1
        xper(m)=x
        yper(m)=y
        relxprev=100*(x-xmimi)/(xmama-xmimi)
      ENDIF
    relx%=100*(x-xmimi)/(xmama-xmimi)
      if (relx% mod 2*100/nptraj =0 and abs(relx%-relxprev%)>1 and m<nptraj)
        m=m+1
        xper(m)=x
        yper(m)=y
        relxprev%=relx%
      ENDIF
  ENDIF

Update_Scr_traj()

mox=mouse(3)
moy=mouse(4)

  if (mox<210 and mox> 34 and moy<220 and moy> 44 and moy-45>mox-35)
    st=st+1
    ID$="XY"
    x=(mox-35)/factorconc
    y=(220-moy)/factorconc
    Init_traj()
  ENDIF

REM **** Terminate run conditions (first to come) *******

  REM **** Steady State ****

  if (abs((x-ssx)/ssx)<0.001 and (abs((y-ssy)/ssy)<0.001 or ssy=0))
    call "beep", 1
    msgbox "99.9% steady state was reached"
    ter$="SS"
    Print_summary()
      if (stage$="traj")
        fend=1
        GOTO MAIN
      ENDIF
  ENDIF

  REM **** 4 valid periods ****

  if (per=5)
    call "beep", 1
    msgbox "Four periods completed"
    ter$="4per"
    Print_summary()
      if (stage$="traj")
        fend=1
        GOTO MAIN
      ENDIF
  ENDIF

  REM **** Extreme values ****

  if (x>2*cmax or y>2*cmax)
    call "beep", 1
    msgbox "Extreme value for a variable"
    ter$="Extr"
    Print_summary()
      if (stage$="traj")
        fend=1
          if (x>2*cmax)
            xmama=cmax
          else
            ymama=cmax
          ENDIF
        GOTO MAIN
      ENDIF
  ENDIF

  REM **** long times ****

  if (t > 5*tmax)
    call "beep", 1
    msgbox "You have reached maximal time"
    ter$="tmax"
    Print_summary()
      if (stage$="traj")
        fend=1
        GOTO MAIN
      ENDIF
  ENDIF

GOTO ITERtraj

' XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX

MAIN:

stage$="main"

  if kin=1 then erase tper

   REM ******* Main Screen Settings ***********

npi=int(100/res%)
npj=npi

  if (tot=0)
    gpi%=int(0.5*npi+1)
    gpj%=int(0.5*npj+1)
  ENDIF

   REM *****  xmama, ymama from trajectory routine

cmax=int(xmama+1)
  if xmama < ymama then cmax=int(ymama+1)
kincmax=cmax:                     ' 1+int(ssx+ssy)

  if (kin=0)
    cmax=10:               ' *int(0.1*B+1)  arbitrary
    kincmax=0.1*cmax
  ENDIF

dim x(npi,npj)
dim y(npi,npj)

  if (dif=1)
    dim ddx(10)
    dim ddy(10)
    dim xe(10)
    dim ye(10)

   REM **** settings used in sub recalc() (NEIGHBOR) ***
    diagfac=0
    l0=npi:                    ' left
    r0=1:                      ' right
    d0=npj:                    ' down
    u0=1:                      ' up
      if (tor=0)
        l0=1
        r0=npi
        d0=1
        u0=npj
      ENDIF
  ENDIF

t0=timer

  REM **** adjust maximal time for the run ****

  if (tmax<40*int(0.25*period+1))
    tmax=40*int(0.25*period+1)
  ENDIF
' i.e. 10 rounded periods or minimum tmax=40 if period=0
' (instead of arbitrary tmax=100)

factortime=150/tmax
factorconc=50/kincmax

tolerance=0.2:            ' ********* fraction of min time

REM ********** Main Action START ***************

  if (ini=1)
    INITIALIZE()
    init$="OK"
  ENDIF

  if (kin=0)
    ssx=xaverage:                ' equilibrium measured in initialize()
    ssy=yaverage
  ENDIF

Print_summary()

t=0
n=0
tmin=100
tm$=""

Init_scr_main()

  if (kin=1)
    erase xper
    erase yper
  ENDIF

ITERATE:

Recalc()
Update_Screen()

moi=mouse(3)
moj=mouse(4)
  if moi*moj > 624 and moi*moj < 54000 then GET_MOUSE()

a$=inkey$
  if a$="S" then Save_state()
  'if a$="L" then Load_state()

  if (t>9*tmax)
    Print_summary()
    END
  ENDIF

  ' if (n mod 20 = 0)
  '   print (timer-t1)/20:       '(time for 1 iter)
  '   t1=timer
  ' ENDIF

GOTO ITERATE

' ---------------------------------------------------------------

SUB  Temporal_behavior()

    REM **** assume temporal instability then check!
  tinst=1
  sumt=axx+ayy
  prodt=axx*ayy-axy*ayx
    if sumt<0 and prodt>0 then tinst=0

END SUB

' ---------------------------------------------------------------

SUB  Spatial_behavior()

    REM **** assume spatial stability then check!
  sinst=0 :              '
  prods1=axx*dify+ayy*difx
  prods2=2*sqr(difx*dify)*sqr(prodt)

    if (prods1 > prods2)
      sinst=1

      lamb2min=prods1/(2*difx*dify):'=0.5*(axx/difx+ayy/dify)
      lamb2crit=lamb2min-sqr(lamb2min^2-prodt/(difx*dify))
      lambcrit=sqr(lamb2crit)

    ENDIF

END SUB

' ---------------------------------------------------------------

SUB Display_Param()

  graphics 0:       ' ********* graphics window settings
  graphics window 50,300,350,250

  call wintitle, "Settings and Parameters:"+" "+Mod0$

  graphics color 80,80,80
  graphics fillrect 170,35,180,45
  graphics fillrect 170,50,180,60
  graphics fillrect 230,35,240,45
  graphics fillrect 230,50,240,60
  graphics fillrect 290,35,300,45
  graphics fillrect 290,50,300,60

  graphics color 0,0,0
  graphics rect 170,35,180,45
  graphics moveto 185,45
  graphics drawtext "kinet"
    if (kin=1)
      graphics filloval 173,38,177,42
    ENDIF
  graphics rect 170,50,180,60
  graphics moveto 185,60
  graphics drawtext "diffus"
    if (dif=1)
      graphics filloval 173,53,177,57
    ENDIF
  graphics rect 230,35,240,45
  graphics moveto 245,45
  graphics drawtext "total"
    if (tot=1)
      graphics filloval 233,38,237,42
    ENDIF
  graphics rect 230,50,240,60
  graphics moveto 245,60
  graphics drawtext "torus"
    if (tor=1)
      graphics filloval 233,53,237,57
    ENDIF
  graphics rect 290,35,300,45
  graphics moveto 305,45
  graphics drawtext "init"
    if (ini=1)
      graphics filloval 293,38,297,42
    ENDIF
  graphics rect 290,50,300,60
  graphics moveto 305,60
  graphics drawtext "hires"
    if (res%=2)
      graphics filloval 293,53,297,57
    ENDIF

  graphics color 100,0,0
  graphics moveto 30,15
  graphics drawtext xpar$+" ="
  graphics drawtext format$(xpar,"##.#")
  graphics moveto 87,15
  graphics drawtext ypar$+" ="
  graphics drawtext format$(ypar,"##.#")

  graphics color 100,50,0
  graphics moveto 170,95
  graphics drawtext "Dx="
  graphics drawtext format$(difx,"##.#")
  graphics fillrect 240,85,341,95
  graphics color 35,0,65
  graphics moveto 170,110
  graphics drawtext "Dy="
  graphics drawtext format$(dify,"##.#")
  graphics fillrect 240,100,341,110
  graphics color 0,0,0
  graphics moveto 170,125
  graphics drawtext "Dy/Dx="
  graphics drawtext format$(dify/difx,"###.#")
  graphics moveto 240,125
  graphics lineto 340,125
  graphics moveto 235,140
  graphics drawtext "0% current     250%"
  graphics color 75,75,75
  graphics moveto 240,128
  graphics lineto 240,85
  graphics moveto 280,128
  graphics lineto 280,85
  graphics moveto 340,128
  graphics lineto 340,85

  graphics color 0,60,60
  graphics moveto 170,160
  graphics drawtext par1$+"="
  graphics drawtext format$(par1,"##.##")
  graphics fillrect 240,150,341,160
  graphics color 0,70,70
  graphics moveto 170,175
  graphics drawtext par2$+"="
  graphics drawtext format$(par2,"##.##")
  graphics fillrect 240,165,341,175
    if (par4$<>"")
      graphics color 0,80,80
      graphics moveto 170,190
      graphics drawtext par3$+"="
      graphics drawtext format$(par3,"##.##")
      graphics fillrect 240,180,341,190
    ENDIF
    if (par4$<>"")
      graphics color 0,90,90
      graphics moveto 170,205
      graphics drawtext par4$+"="
      graphics drawtext format$(par4,"##.##")
      graphics fillrect 240,195,341,205
    ENDIF
  graphics color 75,75,75
  graphics moveto 240,223
  graphics lineto 240,150
  graphics moveto 280,223
  graphics lineto 280,150
  graphics moveto 340,223
  graphics lineto 340,150

  graphics color 0,0,0
  graphics moveto 150,15
  graphics drawtext "Click to change Setup or Param"
  graphics moveto 240,220
  graphics lineto 340,220
  graphics moveto 235,240
  graphics drawtext "0% current     250%"

  graphics color 0,0,0
  moveto 45,155
  graphics drawtext "BEHAVIOR IN"
  graphics moveto 45,170
  graphics drawtext "time   space"
  moveto 5, 247
  graphics drawtext "~~: instable   **: stable"
  moveto 50,185
  graphics drawtext "~~         ~~"
  moveto 50,200
  graphics drawtext "~~         **"
  moveto 50,215
  graphics drawtext "**          ~~"
  moveto 50,230
  graphics drawtext "**          **"
  graphics color 100,0,100
  graphics fillrect 30,176,40,185
  graphics color 70,70,70
  graphics fillrect 30,191,40,200
  graphics color 100,100,0
  graphics fillrect 30,206,40,215
  graphics color 0,0,100
  graphics fillrect 30,221,40,230

REM *************** ypar vs. xpar map ******************

    if (xpar>0 and ypar>0 and kin=1)
      xpar0=xpar
      ypar0=ypar

      xparmax= 0.1*int(10*xpar0)*2
      yparmax= 0.1*int(10*ypar0)*2

      graphics color 0,0,0
      for i=20 to 100 step 20
        graphics moveto 18+i,140
        graphics drawtext format$(i*xparmax/100,"##.#")
        graphics moveto 2,128-i
        graphics drawtext format$(i*yparmax/100,"##.#")
      next i

      graphics moveto 17,138
      graphics drawtext "0"

      map=1
      for k=1 to 99
        for l=1 to 99
          xpar=xparmax*k/100
          ypar=yparmax*l/100
          Par_ID()
          Valid()
            if (vali=0)
              graphics color 0,0,0
            else
              SS_coef()
              Space_stab()
              Spatial_behavior()
                if tinst=1 and sinst=1 then graphics color 100,0,100
                if tinst=1 and sinst=0 then graphics color 70,70,70
                if tinst=0 and sinst=1 then graphics color 100,100,0
                if tinst=0 and sinst=0 then graphics color 0,0,100
            ENDIF
          pset 30+k,125-l
        next l
      next k
      map=0

      graphics color 0,0,0
      graphics rect 30,25,131,126

      xpar=xpar0
      ypar=ypar0

      Par_ID()
      Valid()
      SS_coef()

      for i=30 to 130 step 20
        for j=25 to 125 step 20
          graphics moveto i-2,j
          graphics lineto i+1,j
          graphics moveto i,j+2
          graphics lineto i,j-1
        next j
      next i

      graphics moveto 10,10
      graphics drawtext ypar$
      graphics moveto 133,125
      graphics drawtext xpar$

      graphics color 100,0,0
      moveto 30+xpar*100/xparmax,125-ypar*100/yparmax
      graphics circle 3
      graphics circle 9
    ENDIF

REM ********* END ypar vs.xpar map ***************

  graphics button "Accept",168,220,55,20,"accept%=1:exit sub:exit sub"

  SS_coef()
  Space_stab()
  Spatial_behavior()

    if accept%=1 then exit sub

  Change_Param()

END SUB

' ---------------------------------------------------------------

SUB Kin_0()

   kin=0
   k1=0
   k2=0
   k3=0
   k4=0
   tot=0
   ini=1
   ID_par()

END SUB

' ---------------------------------------------------------------

SUB Change_Param()

    if accept%=1 then GOTO RET3

  WAITING:
    if not mouse(0) then GOTO WAITING
  moxpar=mouse(3)
  moypar=mouse(4)
  REM ***************************** x,y position of last click
    if moxpar<181 and moxpar>170 and moypar< 46 and moypar> 35 then GOTO KINE
    if moxpar<181 and moxpar>170 and moypar< 61 and moypar> 50 then GOTO DIF
    if moxpar<241 and moxpar>230 and moypar< 46 and moypar> 35 then GOTO TOT
    if moxpar<241 and moxpar>230 and moypar< 61 and moypar> 50 then GOTO TOR
    if moxpar<301 and moxpar>290 and moypar< 46 and moypar> 35 then GOTO INI
    if moxpar<301 and moxpar>290 and moypar< 61 and moypar> 50 then GOTO RES

    if moxpar<131 and moxpar> 30 and moypar<126 and moypar> 25 then GOTO XYPAR
    if moxpar<341 and moxpar>240 and moypar< 96 and moypar> 85 then GOTO DX
    if moxpar<341 and moxpar>240 and moypar<111 and moypar>100 then GOTO DY
    if moxpar<341 and moxpar>240 and moypar<161 and moypar>150 then GOTO PAR1
    if moxpar<341 and moxpar>240 and moypar<176 and moypar>165 then GOTO PAR2
    if moxpar<341 and moxpar>240 and moypar<191 and moypar>180 then GOTO PAR3
    if moxpar<341 and moxpar>240 and moypar<206 and moypar>195 then GOTO PAR4
    if moxpar<223 and moxpar>168 and moypar<240 and moypar>220 then GOTO RET3

   GOTO WAITING

 KINE:
   ID$="kin":                ' sets the kinetics flag on/off
     if (kin=1)
       Kin_0()
     else
       kin=1
       Defaults()
       Valid()
       ID_par()
     ENDIF
   GOTO RET3

 DIF:
   ID$="dif":               ' sets  the diffusion flag on/off
     if (dif=1)
       dif=0
       difx=0
       dify=0
     else
       dif=1
       Defaults()
       Valid()
       ID_par()
     ENDIF
   GOTO RET3

 TOT:
   ID$="tot":             ' sets the AVERAGE flag on/off
     if (tot=1)
       tot=0
     else
       tot=1
     ENDIF
   GOTO RET3

 TOR:
   ID$="tor":             ' sets the TORUS flag on/off
     if (tor=1)
       tor=0
     else
       tor=1
     ENDIF
   GOTO RET3

 INI:
   ID$="ini":             ' sets the INITIALIZATION flag on/off
     if (ini=1)
       ini=0
     else
       ini=1
     ENDIF
   GOTO RET3

 RES:
   ID$="res":             ' sets the HiRESOLUTION flag on/off
     if (res%=4)
       res%=2
     else
       res%=4
     ENDIF
   GOTO RET3

 XYPAR:
   ID$="XYPAR":                   ' picks xpar,ypar with mouse
   xpar=0.1*int((moxpar- 30)*xparmax/10)
   ypar=0.1*int((125-moypar)*yparmax/10)
   Par_ID()
   Valid()
     if (xpar=0)
       par$=xpar$
       Par_spec()
     ENDIF
     if (ypar=0)
       par$=ypar$
       Par_spec()
     ENDIF
   GOTO RET3

 DX:
   ID$="Dx":                     ' picks Dx with mouse
   difx=0.1*int((moxpar-240)*difx/4)
     if (difx=0)
       dify=0
       dif=0
     ENDIF
   GOTO RET3

 DY:
   ID$="Dy":                     ' picks Dy with mouse
   dify=0.1*int((moxpar-240)*dify/4)
     if (dify=0)
       difx=0
       dif=0
     ENDIF
   GOTO RET3

 PAR1:
   ID$="par1":                    ' picks par1 with mouse
   par1=0.1*int((moxpar-240)*par1/4)
   Par_ID()
   Valid()
     if (par1=0)
       par$=par1$
       Par_spec()
     ENDIF
   GOTO RET3

 PAR2:
   ID$="par2":                   ' picks par2 with mouse
   par2=0.1*int((moxpar-240)*par2/4)
   Par_ID()
   Valid()
     if (par2=0)
       par$=par2$
       Par_spec()
     ENDIF
   GOTO RET3

 PAR3:
   ID$="par3":                  ' picks par3 with mouse
   par3=0.1*int((moxpar-240)*par3/4)
   Par_ID()
   Valid()
     if (par3=0)
       par$=par3$
       Par_spec()
     ENDIF
   GOTO RET3

 PAR4:
   ID$="par4":                  ' picks par4 with mouse
   par4=0.1*int((moxpar-240)*par4/4)
   Par_ID()
   Valid()
     if (par4=0)
       par$=par4$
       Par_spec()
     ENDIF

 RET3:

   SS_coef()
   Space_stab()
   Spatial_behavior()

   Print_summary()

     if accept%=1 then exit sub

   Display_Param()

END SUB

' ---------------------------------------------------------------

SUB  Col_pal()

  colpal%=30
  for c%=0 to 120
    r%(c%)=50*(1+sin(pi*(c%+colori%)/60))
    g%(c%)=50*(1+sin(pi*(c%+colori%+colpal%)/60))
    b%(c%)=50*(1+sin(pi*(c%+colori%+2*colpal%)/60))
  next c%

END SUB

' ---------------------------------------------------------------

SUB Draw_pal()

  graphics color 100,100,100
  graphics fillrect 276,17,350,127
  graphics color 0,0,0
  graphics moveto 315,125
  graphics lineto 315, 25
  for c%=0 to 5
    graphics moveto 315,(125-20*c%)
    graphics lineto 320,(125-20*c%)
    graphics moveto 322,(128-20*c%)
    graphics drawtext format$(cmax*c%/5,"##.#")
  next c%

  for col%=0 to 100
    graphics color r%(col%),g%(col%),b%(col%)
    pset 287,(125-col%):lineto 302,(125-col%)
  next col%

END SUB

' ---------------------------------------------------------------

SUB Init_scr_traj()

graphics 0:       ' ********* Trajectory graphics window
graphics window 50,300,350,250
call wintitle, "Trajectory:"+" "+Mod0$

graphics color 100,100,100
graphics fillrect 0,0,350,250

graphics color 0,0,0
graphics moveto 228,145: graphics drawtext "t="
graphics moveto 228,160: graphics drawtext "Per#"
graphics moveto 227,177: graphics drawtext "period="
graphics moveto 277,145: graphics drawtext "dt="
graphics moveto 277,160: graphics drawtext "mi"
graphics moveto 277,175: graphics drawtext "ma"
graphics moveto 50,13
graphics drawtext "fastest step  Click to restart"
graphics rect 225,18,276,132
graphics rect 128,0,226,18

graphics moveto 275,250
graphics lineto 275,  0
graphics rect 275,131,350,180
graphics rect 225,131,276,197

graphics moveto 315,15
graphics drawtext "Conc."
Draw_pal()

graphics color 0,0,0
graphics fillrect 35,45,211,221

graphics triangle 35,45,35,221,211,221,25,25,25

for c=0 to 0.8*kincmax step 0.2*kincmax
  graphics color 100,0,0
  graphics moveto  35,220-factorconc*c
  graphics lineto  32,220-factorconc*c
  graphics moveto   1,225-factorconc*c
  graphics drawtext format$(c,"##.#")

  graphics color 30,30,30
  graphics moveto  35,220-factorconc*c
  graphics lineto 210,220-factorconc*c
  graphics moveto  35+factorconc*c, 45
  graphics lineto  35+factorconc*c,220

  graphics color 0,75,0
  graphics moveto 35+factorconc*c,223
  graphics lineto 35+factorconc*c,220
  graphics moveto 26+factorconc*c,238
  graphics drawtext format$(c,"##.#")
next c

graphics color 0,75,0
moveto 35+factorconc*ssx,45
lineto 35+factorconc*ssx,220
graphics color 100,0,0
moveto 35,220-factorconc*ssy
lineto 210,220-factorconc*ssy

REM | Calculate scaling factor for vectors display such that at
REM | [x,y] position, the length of vector {dx+dy} is in the range
REM | 0.8-8% of the scale (=kincmax).

ampmax=0.8*sqr(2)*0.1*kincmax:   ' 80% of diagonal of grid element

for x=0.05*kincmax to 0.9*kincmax step 0.1*kincmax
  for y=0.05*kincmax to 0.9*kincmax step 0.1*kincmax
    tmin=1:                  ' reset
    Min_time(x,y)
    dt=tolerance*tmin
    Differ()

    amp=sqr(idx^2+idy^2)/ampmax

    for tf%=2 to -1 step -1
      if (amp <10^(-tf%) and amp >= 10^(-tf%-1))
        tfactor=10^tf%
        idx=tfactor*idx
        idy=tfactor*idy
      ENDIF
    next tf%

      if tfactor=0.1 then graphics color 100,100,100
      if tfactor=  1 then graphics color 100,100,0
      if tfactor= 10 then graphics color 0,100,100
      if tfactor=100 then graphics color 100,0,100
    moveto 35+factorconc*x,220-factorconc*y
    graphics circle 2
    graphics lineto  35+factorconc*(x+idx),220-factorconc*(y+idy)
  next y
next x

graphics color 100,100,100
graphics fillrect 227,21,274,129
graphics color 0,0,0
graphics moveto 230,23
graphics circle 3
graphics lineto 270,23
graphics triangle 270,23,265,21,265,25
graphics moveto 228,38
graphics drawtext "vector "
graphics moveto 228,53
graphics drawtext "[dx+dy]"
graphics moveto 228,68
graphics drawtext "scale:  "
graphics moveto 240,83
graphics drawtext " x0.1"
graphics moveto 240,98
graphics drawtext " x  1"
graphics moveto 240,113
graphics drawtext " x 10"
graphics moveto 240,128
graphics drawtext " x100"
graphics rect 229,73,239,83
graphics rect 229,88,239,98
graphics color 100,100,0
graphics fillrect 230,89,238,97
graphics color 0,100,100
graphics fillrect 229,103,239,113
graphics color 100,0,100
graphics fillrect 229,118,239,128

graphics color 100,0,0
graphics moveto 2,51
graphics drawtext "[Y]"
graphics moveto 5,13
graphics drawtext "range"
graphics color 0,75,0
graphics moveto 202,238: graphics drawtext "[X]"
graphics moveto 232,210: graphics drawtext "range"


END SUB

' -------------------------------------------------------------

SUB Init_traj()

  t=0
  n=0
  m=0
  per=-1
  period=0
  tmin=100
  tm$=""

    REM ***** initialize absolute extrema

  xmama=0.01*ssx
  ymama=0.01*ssy
  xmimi=cmax
  ymimi=cmax

  dtmax=0.00000001
  dtmin=100

  graphics color 100,100,100
  graphics moveto 35+factorconc*x,220-factorconc*y
  graphics circle 5

END SUB

' ---------------------------------------------------------------

 SUB Extrema(x0,y0)

    if x0>xma then xma=x0
    if x0<xmi then xmi=x0

    if (x0<0 and stage$="main")
      ERR_ID$ = "X turns negative"
    ENDIF

    if y0>yma then yma=y0
    if y0<ymi then ymi=y0

    if (y0<0 and stage$="main")
      ERR_ID$ = "Y turns negative"
    ENDIF

    if (stage$="traj")
      if x0>xmama then xmama=x0
      if x0<xmimi then xmimi=x0

      if y0>ymama then ymama=y0
      if y0<ymimi then ymimi=y0
    ENDIF

END SUB

' ---------------------------------------------------------------

SUB dtextrema(dt0)

    if dt0 > dtmax then dtmax=dt0
    if dt0 < dtmin then dtmin=dt0

END SUB

' ---------------------------------------------------------------

SUB Recalc_traj()

  Min_time(x,y)

  dt=tolerance*tmin
  dtextrema(dt)

  teff=100*res%*res%*tmin/(timer-t0)
     REM **** = 400/tolerance * dt_alg/dt_actual

  t0=timer
  t=t+dt
  n=n+1
  Reset_extr()

  Differ()

  dmax=0
    if abs(idx) > dmax then dmax=abs(idx)
    if abs(idy) > dmax then dmax=abs(idy)

  x=x+idx
  y=y+idy
  Extrema(x,y)

  REM **** determine if and when Y vs.X reaches a maximum
  REM **** i.e., dy changes sign from pos to neg (or null)

    if (per=-1 and oldsgndy>sgn(idy))
      per=0
      tper(0)=t
      ' ?n,per,t
    ENDIF

  REM **** Measure the time to complete one cycle

    if (per>-1 and per<11 and oldsgndy>sgn(idy))
      per=per+1
      tper(per)=t
      period=t-tper(per-1)
      ' ?n,per,t,period
    ENDIF

  REM **** Store the sign of the current dy ****

  oldsgndy=sgn(idy)

END SUB

' ---------------------------------------------------------------

SUB Update_scr_traj()

  xtd=x:            ' for display purposes only
  ytd=y

    if x>cmax then xtd=cmax
    if y>cmax then ytd=cmax

  cx%=100*xtd/cmax:                    ' mod 120
  c%=100*ytd/cmax:                     ' mod 120

  graphics color r%(c%),g%(c%),b%(c%)
    if (per = 4)
      graphics color 100,0,100
      graphics moveto 35+factorconc*xtd,220-factorconc*ytd
      graphics circle 3
    ENDIF

    if n>1 then graphics lineto 35+factorconc*xtd,220-factorconc*ytd

  graphics color rcp%,gcp%,bcp%
  graphics fillrect 0,17,127,30
  graphics color 90,90,90
  graphics fillrect 226,  0,275, 17
  graphics fillrect 299,132,348,175
  graphics fillrect 276,  0,287,125
  graphics fillrect 303,  0,314,125
  graphics fillrect 240,132,275,143
  graphics fillrect 227,215,275,250
  graphics fillrect 258,145,275,160

  graphics fillrect 210, 32,223,220
  graphics fillrect  35, 32,225, 45

  graphics color 0,0,0
  graphics filloval 277,179,347,249

  graphics color 100,0,0
  graphics moveto 1,28
  graphics drawtext format$(ymimi,"#.#-")
    if (xmama < 1000)
      graphics drawtext format$(ymama,"##.#")
    else
      graphics drawtext format$(ymama,"#.#E#")
    ENDIF
  graphics triangle 303,125-c%,313,125-c%,313,120-c%,100,0,0
  graphics triangle 210,220-factorconc*ytd,223,220-factorconc*ytd, 223,207-factorconc*ytd,100,0,0
  graphics moveto 303,125-100*ssy/cmax: ' mod 120
  graphics lineto 314,125-100*ssy/cmax: ' mod 120

  graphics color 0,75,0
  graphics moveto 227,230
  graphics drawtext format$(xmimi,"#.#-")
  moveto 227,245
    if (xmama < 1000)
      graphics drawtext format$(xmama,"##.#")
    else
      graphics drawtext format$(xmama,"#.#E#")
    ENDIF
  graphics triangle 277,120-cx%,277,125-cx%,286,125-cx%,0,75,0
  graphics triangle 35+factorconc*xtd,32,35+factorconc*xtd, 45,48+factorconc*xtd,32,0,75,0
  graphics moveto 277,125-100*ssx/cmax: ' mod 120
  graphics lineto 285,125-100*ssx/cmax: ' mod 120

  graphics color 0,0,0
  graphics moveto 300,145
  graphics drawtext format$(dt,"#.#E+##")

  graphics moveto 300,160
  graphics drawtext format$(dtmin,"#.#E+##")
  graphics moveto 300,175
  graphics drawtext format$(dtmax,"#.#E+##")

  graphics moveto 75,26
  graphics drawtext tm$

  graphics moveto 243,145
  graphics drawtext format$(t,"###.#")
  graphics moveto 258,160
  graphics drawtext format$(per,"##")
  graphics moveto 226,193
  graphics drawtext format$(period,"###.####")

  graphics color r%(c%),g%(c%),b%(c%)
  graphics moveto 312,214
  lineto 312+(idx*34/dmax),214-(idy*34/dmax)
  graphics pset 35+factorconc*xtd,220-factorconc*ytd

END SUB

' ---------------------------------------------------------------

SUB Init_scr_main()

graphics 0:       ' ********* Main graphics window
graphics window 50,300,350,250
call wintitle, "Main Screen:"+" "+Mod0$

graphics color 100,100,100
graphics fillrect 0,0,350,250
graphics color 90,90,90
graphics fillrect 126,25,149,125
graphics color 0,75,0
graphics moveto 25,15: graphics drawtext "[X]:"
graphics color 100,0,0
graphics moveto 50+res%*npi,15: graphics drawtext "[Y]:"

graphics color 0,0,0
graphics moveto 1,45
graphics drawtext "Tst:"
graphics moveto 8,60
  if (tinst=1)
    graphics drawtext "~"
  else
    graphics drawtext "*"
  ENDIF
graphics moveto 1,75
graphics drawtext "Sst:"
graphics moveto 8,90
  if (sinst=1)
    graphics drawtext "~"
  else
    graphics drawtext "*"
  ENDIF
graphics moveto 1,105
graphics drawtext "tor:"
graphics moveto 8,120
  if (tor=1)
    graphics drawtext "+"
  else
    graphics drawtext "-"
  ENDIF
graphics moveto 25,142
graphics drawtext "resol ="
graphics drawtext format$(npi,"###x")
graphics drawtext format$(npj,"###")
graphics moveto 155,142
graphics drawtext "Real time="
graphics moveto 0,150
graphics lineto 350,150
graphics moveto 315,15
graphics drawtext "Conc."
graphics moveto 277,146
graphics drawtext "Iter#"

graphics moveto 279,165:graphics drawtext "Click-info"
graphics moveto 278,185:graphics drawtext "i;j:"
graphics moveto 278,200:graphics drawtext "X="
graphics moveto 278,215:graphics drawtext "Y="
graphics moveto 278,230:graphics drawtext "t="
graphics moveto 278,245:graphics drawtext "dt="

graphics moveto 275,0: graphics lineto 275,250
graphics moveto 315,25: graphics lineto 315,125
Draw_pal()

graphics color 0,0,0
graphics fillrect 30,175,181,226
for tg=0 to tmax step 0.25*tmax
  graphics moveto 30+factortime*tg,228
  graphics lineto 30+factortime*tg,225
  graphics moveto 20+factortime*tg,240
  graphics drawtext format$(tg,"###")
next tg
for c=0 to kincmax step 0.5*kincmax
  graphics moveto 27,(225-factorconc*c)
  graphics lineto 30,(225-factorconc*c)
  graphics moveto 1,(230-factorconc*c)
  graphics drawtext format$(c,"##.#")
next c

graphics fillrect 215,175,266,226
graphics moveto 187,176
graphics drawtext "i  d"
graphics color 100,0,0
moveto 206,175
graphics drawtext "Y"
graphics color 0,75,0
moveto 205,240: graphics drawtext "0      X   "
graphics drawtext format$(kincmax,"##.#")

  REM **** Draw sketch of trajectory
   if (kin=1)
     if (period>0)
       graphics color 100,0,100
       moveto 215+factorconc*xper(1),225-factorconc*yper(1)
       graphics circle 3
       for m=2 to nptraj
         if xper(m)=0 then EXIT FOR
         graphics lineto 215+factorconc*xper(m),225-factorconc*yper(m)
       next m
       graphics color 0,0,0
     ENDIF
   ENDIF

graphics color 0,0,0
moveto 105,163
graphics drawtext "vs. time      |dx+dy|  Y vs. X"

graphics color 100,100,100
moveto 215+factorconc*xp,225-factorconc*yp
graphics circle 4

graphics color 0,75,0
moveto 5,163
graphics drawtext "[X] "
graphics color 100,0,0
graphics drawtext "[Y]"
graphics color 100,0,100
moveto 48,163

  if (tot=0)
    graphics drawtext format$(gpi%,"{###;")
    graphics drawtext format$(gpj%,"###}")
  else
    graphics drawtext "{av.grid}"
    graphics rect 24,24,126,126
    graphics rect 149,24,251,126
  ENDIF

graphics color 0,100,0
moveto 20,(225-factorconc*ssx)
lineto 29,(225-factorconc*ssx)
moveto (215+factorconc*ssx),225
lineto (215+factorconc*ssx),175
graphics color 100,0,0
moveto 20,(225-factorconc*ssy)
lineto 29,(225-factorconc*ssy)
moveto 215,(225-factorconc*ssy)
lineto 265,(225-factorconc*ssy)

END SUB

' ---------------------------------------------------------------

SUB INITIALIZE()

    if kin=0 then GOTO NOKIN

  REM ***************** kin=1 dif=0 => homogeneous reaction

    if (dif=0)
      for i%=1 to npi
        for j%=1 to npj
          x(i%,j%) = ssx + 0.5*ssx
          y(i%,j%) = ssy
        next j%
      next i%
      GOTO UPD_SCR
    ENDIF

  REM **************** kin=1 dif=1 => heterogeneous reaction

  for i%=1 to npi:    ' start from homogeneous steady state
    for j%=1 to npj
      x(i%,j%) = ssx
      y(i%,j%) = ssy
    next j%
  next i%

  REM ********* 3 alternatives for perturbation

  for n%=1 to 0.2*npi*npj:    ' change x at 20% of the grid
    i%=rnd(npi+1)
    j%=rnd(npj+1)
    x(i%,j%)=ssx + 0.5*ssx
  next n%

  ' x(gpi%,gpj%)=1.5*ssx: 'insert perturbation at single point

  ' for i%=1 to npi:         ' insert random perturbation in x
  '   for j%=1 to npj
  '     x(i%,j%)=rnd(1.5*ssx)
  '   next j%
  ' next i%

  GOTO UPD_SCR

REM ************************ kin=0 dif=1 => simple diffusion

NOKIN:

  for i%=npi*.7 to npi*.9
    for j%=npj*.5 to npj*.7
      x(i%,j%) = 0
      y(i%,j%) = cmax
    next j%
  next i%

  for i%=npi*.1 to npi*.3
    for j%=npj*.2 to npj*.4
      x(i%,j%) = cmax
      y(i%,j%) = 0
    next j%
  next i%
  xmama=cmax
  ymama=cmax

 UPD_SCR:

  Reset_extr()

  for i%=1 to npi
    for j%=1 to npj
      Extrema(x(i%,j%),y(i%,j%))
      xtot=xtot+x(i%,j%)
      ytot=ytot+y(i%,j%)
    next j%
  next i%

  xaverage=xtot/npi/npj
  yaverage=ytot/npi/npj

    if (tot=1)
      xp=xaverage
      yp=yaverage
    else
      xp=x(gpi%,gpj%)
      yp=y(gpi%,gpj%)
    ENDIF

  gxma=xma-xmi
  oldgxma=gxma
    if oldgxma=0 then oldgxma=1

  gyma=yma-ymi
  oldgyma=gyma
    if oldgyma=0 then oldgyma=1

  dmax=1:  ' large number to minimize length of [dx+dy] on first draw

END SUB

' ---------------------------------------------------------------

SUB Reset_extr()

  xma=0:                              ' 0.1*xmimi
  xmi= 10*xmama
  yma=0:                              ' 0.1*ymimi
  ymi= 10*ymama

  if (stage$="main")
    xtot=0
    ytot=0
      if (dif=1)
        gxma=0:                             ' new
        gyma=0:                             ' new

        ddxsum=0:                           ' new
        ddysum=0:                           ' new
        idxsum=0:                           ' new
        idysum=0:                           ' new
      ENDIF
  ENDIF

END SUB

' ---------------------------------------------------------------

SUB Neighbor_ID()

  e=e+1
  p=i%+f%
  q=j%+g%

    if p= 0    then p=l0:    ' look for border left
    if p=npi+1 then p=r0:    ' look for border right
    if q= 0    then q=d0:    ' look for border down
    if q=npj+1 then q=u0:    ' look for border up

END SUB

' ---------------------------------------------------------------

SUB Dif_Anal()

  REM ********** NEIGHBORS: DIFFUSION ANALYSIS ***************

REM | Calculate gradients around central pixel (weighted for diagonal);
REM | Calculate cumulative diffusion contribution to central pixel(+);
REM | Test for size of changes relative to gridwide maximal gradients

  dtx=dt*difx
  dty=dt*dify
  e=0
  dxe=0
  dye=0

  REM ************** Scan neighbors *****************
  REM **** convention: gradient = [neighbor - central]

  for f%=-1 to +1
    for g%=-1 to +1

      Neighbor_ID()

      xe(e)=x(p,q)
      ye(e)=y(p,q)

        if (e mod 2<>0)
          if (diagfac>0)
            dtxdia=dtx*diagfac
            dtydia=dty*diagfac
            ddx(e)=dtxdia*(xe(e)-x)
            ddy(e)=dtydia*(ye(e)-y)
            dxe=dxe+ddx(e)
            dye=dye+ddy(e)
          ENDIF
        else
          ddx(e)=dtx*(xe(e)-x)
          ddy(e)=dty*(ye(e)-y)
          dxe=dxe+ddx(e)
          dye=dye+ddy(e)
        ENDIF

    next g%
  next f%

  REM **** Test for depletion/overshoot in environment

    if (abs(dxe)>abs(oldgxma)*tolerance)
      ERR_ID$ = "dif X"
      dtflag$ = "FALSE"
      er=er+1: ' improper min_time error counter
    ENDIF

    if (abs(dye)>abs(oldgyma)*tolerance)
      ERR_ID$ = "dif Y"
      dtflag$ = "FALSE"
      er=er+1
    ENDIF

END SUB

' ---------------------------------------------------------------

SUB Inter_Anal()

  REM ************** INTERACTIONS ANALYSIS *******************

  Differ()

  REM **** Test for depletion/overshoot
    if (abs(idx)>x*tolerance)
      ERR_ID$ = "kin X": ' maybe useful for feedback to ID error
      dtflag$ = "FALSE"
      er=er+1
    ENDIF

    if (abs(idy)>y*tolerance)
      ERR_ID$ = "kin Y"
      dtflag$ = "FALSE"
      er=er+1
    ENDIF

END SUB

' ---------------------------------------------------------------

SUB Gradmax(gx0,gy0)

    if (abs(gx0) > gxma)
      gxma=abs(gx0)
    ENDIF

    if (abs(gy0) > gyma)
      gyma=abs(gy0)
    ENDIF

END SUB

' ---------------------------------------------------------------

SUB Reduce_dt()

    if n>0
      t=t-dt
      n=n-1
      dt=dt/2
      dtflag$ = "TRUE"
      ERR_ID$ = "":     'reset no error state
    ENDIF

END SUB

' ---------------------------------------------------------------

SUB Recalc()

tmin=100
tm$=""

Min_time(xma,yma)

dt=tolerance*tmin

teff=400*tmin/(timer-t0)
REM **** = 400/tolerance * dt_alg/dt_actual

dtflag$ = "TRUE": ' *********** NEW **************

NEW_DT:

t0=timer
t=t+dt
n=n+1

Reset_extr()

for i%=1 to npi
  for j%=1 to npj
    x=x(i%,j%)
    y=y(i%,j%)

      if (dif=1) then Dif_Anal()

      if (kin=1) then Inter_Anal()

REM | Test for size of diffusion or interactions changes relative to
REM | gridwide maximal gradients, or local concentrations.
REM | In case rel.change > tolerance, reduce dt by a factor of 2, and
REM | restart iteration.

      if (dtflag$ = "FALSE")
        'print n, er, dt, ERR_ID$, i%, j%: 'Identify error
        'print fre:                        'test for memory leak
        Reduce_dt()
        GOTO NEW_DT
      ENDIF


REM | Update concentrations for neighbors and central pixel.
REM | The overall extrema (x,y and their cumulative gradients)
REM | are retrieved for dt calculation in the next iteration.

REM **** Update for Diffusion *****************

    if (dif=1)
      e=0
      for f%=-1 to +1
        for g%=-1 to +1

          Neighbor_ID()

            if (e mod 2<>0)
              if (diagfac>0)
REM **** update diagonal for diffusion (-, decreases if ddx>0)
                x(p,q)=xe(e)-ddx(e)
                y(p,q)=ye(e)-ddy(e)
                Extrema(x(p,q),y(p,q))
                Gradmax((xe(e)-x)*diagfac,(ye(e)-y)*diagfac)
              ENDIF
            else

REM **** update neighbor for diffusion (-, decreases if ddx>0)
              x(p,q)=xe(e)-ddx(e)
              y(p,q)=ye(e)-ddy(e)
              Extrema(x(p,q),y(p,q))
              Gradmax((xe(e)-x),(ye(e)-y))
            ENDIF

        next g%
      next f%

REM **** update central for diffusion (+, increases if ddx>0)
    x=x+dxe
    y=y+dye

      if (tot=0 and i%=gpi% and j%=gpj%)
        ddxp=dxe
        ddyp=dye
      ENDIF

      if (tot=1)
        ddxsum=ddxsum+dxe
        ddysum=ddysum+dye
      ENDIF

  ENDIF

    if (kin=1)

REM **** update pixel for interaction (+, incremented if dx>0)
      x(i%,j%)=x+idx
      y(i%,j%)=y+idy
      Extrema(x(i%,j%),y(i%,j%))

        if (tot=0 and i%=gpi% and j%=gpj%)
          idxp=idx
          idyp=idy
        ENDIF

        if (tot=1)
          idxsum=idxsum+idx
          idysum=idysum+idy
        ENDIF

    ENDIF

    xtot=xtot+x(i%,j%)
    ytot=ytot+y(i%,j%)

      if (tot=0 and i%=gpi% and j%=gpj%)
        dxp=idx+dxe: ' + interaction, + diffusion contributions
        dyp=idy+dye
        xp=x(i%,j%)
        yp=y(i%,j%)
      ENDIF

  next j%
next i%

REM **** store current gradient maxima for the next iteration

oldgxma=gxma
oldgyma=gyma

xaverage=xtot/npi/npj
yaverage=ytot/npi/npj

  if (tot=1)
    xp=xaverage
    yp=yaverage
    ddxp=ddxsum/npi/npj
    ddyp=ddysum/npi/npj
    idxp=idxsum/npi/npj
    idyp=idysum/npi/npj
    dxp=idxp+ddxp
    dyp=idyp+ddyp
  ENDIF

dmax = 0

  if abs(ddxp) > dmax then dmax=abs(ddxp)
  if abs(ddyp) > dmax then dmax=abs(ddyp)
  if abs(idxp) > dmax then dmax=abs(idxp)
  if abs(idyp) > dmax then dmax=abs(idyp)
  if abs(dxp) > dmax then dmax=abs(dxp)
  if abs(dyp) > dmax then dmax=abs(dyp)

END SUB

'----------------------------------------------------------------

SUB  GET_MOUSE()

    if moi<125 and moi> 24 and moj<126 and moj> 25 then GOTO XY
    if moi<250 and moi>149 and moj<126 and moj> 25 then GOTO YX
    if moi<150 and moi>124 and moj<126 and moj> 25 then GOTO XYAVE
    if moi<303 and moi>286 and moj<126 and moj>  4 then GOTO COLOR
    if moi<350 and moi>315 and moj<125 and moj>  4 then GOTO COLSC

  GOTO RET1

  XY:
    ID$="XY"
    ci%=(moi-25+0.5*res%)/res%
    cj%=npj-(moj-25-0.5*res%)/res%
    ij$=str$(ci%)+"; "+str$(cj%)
    xc=x(ci%,cj%)
    yc=y(ci%,cj%)
  GOTO UPDATE_INFO

  YX:
    ID$="YX"
    ci%=(moi-150+0.5*res%)/res%
    cj%=npj-(moj-25-0.5*res%)/res%
    ij$=str$(ci%)+"; "+str$(cj%)
    yc=y(ci%,cj%)
    xc=x(ci%,cj%)
  GOTO UPDATE_INFO

  XYAVE:
    ID$="XYav"
    ij$="gridav"
    xc=xaverage
    yc=yaverage
  GOTO UPDATE_INFO

  COLOR:
    ID$="Col"
    cj%=125-moj
    colpick=colpick+1
      if (colpick mod 2 = 1)
        oldcol=cj%
      else
        newcol=cj%
        colori%=colori%-newcol+oldcol
        Col_pal()
        Draw_pal()
      ENDIF
  GOTO RET1

  COLSC:
    ID$="Scol"
    scj%=125-moj
      if (scj% > 100)
        cmax=2*cmax
      else
        cmax=int(scj%*cmax/100+0.5)
          if cmax=0 then cmax=0.5
      ENDIF
    Draw_pal()
  GOTO RET1

 UPDATE_INFO:
  graphics color 100,100,100
  graphics fillrect 298,170,350,250
  graphics color 0,0,0
  graphics moveto 306,185
  graphics drawtext ij$
  graphics moveto 300,200
    if (xc < 1000)
      graphics drawtext format$(xc,"###.###")
    else
      graphics drawtext format$(xc,"#.##E+#")
    ENDIF
  graphics moveto 300,215
    if (yc < 1000)
      graphics drawtext format$(yc,"###.###")
    else
      graphics drawtext format$(yc,"#.##E+#")
    ENDIF
  graphics moveto 300,230
  graphics drawtext format$(t,"###.###")
  graphics moveto 300,245
  graphics drawtext format$(dt,"#.#E+##")

  RET1:

END SUB

' ---------------------------------------------------------------

SUB Update_Screen()

  cxp%=100*xp/cmax
    if cxp%>120 then cxp%=120
  cyp%=100*yp/cmax
    if cyp%>120 then cyp%=120

    if xp>kincmax then xp=kincmax
    if yp>kincmax then yp=kincmax

  xmad=xma
    if xmad>1.2*cmax then xmad=1.2*cmax
  ymad=yma
    if ymad>1.2*cmax then ymad=1.2*cmax

  graphics color 100,100,100
  graphics fillrect 46,2,149,20
  graphics fillrect 171,2,275,20
  graphics color 90,90,90
  graphics fillrect 222,129,270,147
  graphics fillrect 269,0,274,127
  graphics fillrect 30,167,180,174

  graphics fillrect 276,0,287,132

  graphics color rcp%,gcp%,bcp%
  graphics fillrect 113,126,154,150

  graphics color 0,75,0
  graphics moveto 276,125-100*ssx/cmax
  graphics lineto 286,125-100*ssx/cmax
  graphics triangle 277,125-100*xmad/cmax,283,125-100*xmad/cmax, 277,132-100*xmad/cmax,0,0,0
  graphics triangle 277,119-100*xmi/cmax,277,125-100*xmi/cmax, 283,125-100*xmi/cmax,0,0,0
  graphics color 0,0,0
  graphics moveto 277,125-100*xmad/cmax
  graphics lineto 286,125-100*xmad/cmax
  graphics moveto 277,125-100*xmi/cmax
  graphics lineto 286,125-100*xmi/cmax

  graphics triangle 277,122-cxp%,277,128-cxp%,286,125-cxp%,0,75,0

  graphics color 90,90,90
  graphics fillrect 303,0,314,132
  graphics color 100,0,0
  graphics moveto 303,125-100*ssy/cmax
  graphics lineto 313,125-100*ssy/cmax
  graphics triangle 306,125-100*ymad/cmax,313,125-100*ymad/cmax, 313,133-100*ymad/cmax,0,0,0
  graphics triangle 307,125-100*ymi/cmax,313,125-100*ymi/cmax, 313,118-100*ymi/cmax,0,0,0
  graphics color 0,0,0
  graphics moveto 303,125-100*ymad/cmax
  graphics lineto 312,125-100*ymad/cmax
  graphics moveto 303,125-100*ymi/cmax
  graphics lineto 312,125-100*ymi/cmax

  graphics triangle 302,125-cyp%,313,122-cyp%,313,128-cyp%,100,0,0

  graphics color 90,90,90
  graphics fillrect 215,167,274,174
  graphics fillrect 267,167,274,225
  graphics triangle 215+factorconc*xp,168,215+factorconc*xp,174, 221+factorconc*xp,168,0,75,0
  graphics triangle 267,225-factorconc*yp,273,225-factorconc*yp, 273,218-factorconc*yp,100,0,0

  graphics color 0,0,0
  graphics fillrect 155,143,213,144
  graphics filloval 182,193,213,225
  graphics filloval 181,177,197,193
  graphics filloval 198,177,214,193

  graphics fillrect 270,(125-teff),273,125
  graphics moveto 230,142
  graphics drawtext format$(t,"###.##")
  graphics moveto 120,142
  graphics drawtext tm$
  graphics moveto 309,146
  graphics drawtext format$(n,"#####")

  tg=t
    if tg>tmax then tg=t-int(t/tmax)*tmax

  graphics triangle 30+factortime*tg,168,30+factortime*tg,175, 36+factortime*tg,168,0,0,0


  if (int(factortime*tg) mod 3 = 0)
    graphics color 90,90,90
    graphics pset 30+factortime*tg,225-50*(0.25*log10(dt)+1):'(0.0001-1)
    graphics color 0,75,0
    graphics pset 30+factortime*tg,225-factorconc*xma
    graphics pset 30+factortime*tg,225-factorconc*xmi
    graphics color 100,0,0
    graphics pset 30+factortime*tg,225-factorconc*yma
    graphics pset 30+factortime*tg,225-factorconc*ymi
  ENDIF

  graphics color 0,75,0
  graphics moveto 46,15
  graphics drawtext format$(xmi,"##.#-")
    if (xma < 1000)
      graphics drawtext format$(xma,"###.#")
    else
      graphics drawtext format$(xma,"#.#E#")
    ENDIF
  graphics drawtext format$(xmama," [##.#]")
  graphics pset 30+factortime*tg,225-factorconc*xp

  graphics color 100,0,0
  graphics moveto 171,15
  graphics drawtext format$(ymi,"##.#-")
    if (yma < 1000)
      graphics drawtext format$(yma,"###.#")
    else
      graphics drawtext format$(yma,"#.#E#")
    ENDIF
  graphics drawtext format$(ymama," [##.#]")
  graphics pset 30+factortime*tg,225-factorconc*yp

  graphics color rcp%,gcp%,bcp%
  graphics pset 215+factorconc*xp,225-factorconc*yp
    if (n > 1)
      graphics moveto 197,209
      lineto 197+dxp*16/dmax,209-16*dyp/dmax
      graphics moveto 189,185
      lineto 189+idxp*8/dmax,185-8*idyp/dmax
      graphics moveto 206,185
      lineto 206+ddxp*8/dmax,185-8*ddyp/dmax
    ENDIF

  for i%=1 to npi
    for j%=1 to npj
      cx%=100*x(i%,j%)/cmax mod 120
      cy%=100*y(i%,j%)/cmax mod 120
      graphics color r%(cx%),g%(cx%),b%(cx%)
      graphics fillrect 25+res%*(i%-1),25+res%*(npj-j%), 25+res%*i%,25+res%*(npj-j%+1)
     graphics color r%(cy%),g%(cy%),b%(cy%)
     graphics fillrect 150+res%*(i%-1),25+res%*(npj-j%), 150+res%*i%,25+res%*(npj-j%+1)
    next j%
  next i%

  graphics color 0,0,0
  graphics pset 30+factortime*tg,248-int(t/tmax)

  graphics color 100,0,100
    if ((n mod 2)=0)
      graphics fillrect 155,143,213,144
        if (tot=0)
          graphics rect 25+res%*(gpi%-1),25+res%*(npj-gpj%), 25+res%*gpi%,25+res%*(npj-gpj%+1)
          graphics rect 150+res%*(gpi%-1),25+res%*(npj-gpj%), 150+res%*gpi%,25+res%*(npj-gpj%+1)
        ENDIF
    ENDIF

END SUB

' ---------------------------------------------------------------

SUB Print_summary()

  print
  print "*************";" ";Mod0$;" ";"*************"
  print Mod1$;"=";k1,"A =";A
  print Mod2$;"=";k2,"B =";B
  print Mod3$;"=";k3,"Dx=";difx
  print Mod4$;"=";k4,"Dy=";dify: print
    if (kin=0)
      print "No reaction occuring."
      print "Reaching an equilibrium ";
        if (init$="OK")
          print "at"
          print "  Xeq=";ssx;"  ";"Yeq=";ssy
        ENDIF
      print
      GOTO RET2
    ENDIF
  print "*** ";dxdt$
  print "*** ";dydt$
  print "* ";ssx$;"   ";ssy$
  print "* ";axx$+"  "+axy$
  print "* ";ayx$+"  "+ayy$
  print
  print "* Steady state:   ";
  print "Xss = "; ssx; "   and Yss = "; ssy
  print
  print "A test of critical values for ";ypar$;" ";
  print "yielded:"

  print "** Temporal ";
    if tinst = 1 then print "in";
  print "stability => ";
    if tinst = 0 then print "NO ";
    if (dif=1 and sinst=1)
      print "LOCAL ";
    else
      print "GLOBAL ";
    ENDIF
  print "OSCILLATION."
    if (dif=0)
      print "No diffusion occuring."
      GOTO RET2
    ENDIF
  print "**  Spatial ";
    if sinst = 1 then print "in";
  print "stability => ";
    if (sinst = 0)
      print "NO ";
    else
        if (tinst = 0)
          print "STATIC ";
        else
          print "DYNAMIC ";
        ENDIF
    ENDIF
  print "PATTERNS."
    if sinst = 0 then GOTO RET2
  print "   Critical wavelength = ";2*pi/lambcrit
    if tinst=0 and sinst=1 then print " *** DIFFUSIVE INSTABILITY ***"

 RET2:

    if (fend=1)
      print "period=";period;"   ";"max Y=";ymama, ter$
    ENDIF

END SUB

' ---------------------------------------------------------------

SUB Save_state()

  open "SFPutFile" for output as #1: ' open standart save dialog
  print #1,"k1";",";"k2";",";"k3";",";"k4";",";"";",";Mod0$
  print #1,k1;",";k2;",";k3;",";k4;
  print #1,",";"";",";Mod1$;",";"";",";dxdt$
  print #1,"A";",";"B";",";"Dx";",";"Dy";",";"";",";Mod2$;",";"";",";dydt$
  print #1,A;",";B;",";difx;",";dify;
  print #1,",";"";",";Mod3$;",";"";",";ssx$;",";"";",";ssy$
  print #1,"Xss";",";"Yss";",";"Bt_cr";",";"Bs_cr";",";"";",";Mod4$;",";"";",";axx$;",";"";",";axy$
  print #1,ssx;",";ssy;",";Bcrt;",";Bcrs;
  print #1,",";"";",";"";",";"";",";ayx$;",";"";",";ayy$
  print #1,"time";",";"dt";",";"int.const";",";"#iter"
  print #1,t;",";dt;",";tolerance;",";n
  print #1,"torus";",";"diag";",";"npi";",";"npj"
  print #1,tor;",";diagfactor;",";npi;",";npj
  print #1,
  print #1,"i";",";"j";",";"X";",";"Y"
  for i%=1 to npi
    for j%=1 to npj
      print #1,i%;",";j%;",";x(i%,j%);",";y(i%,j%)
    next j%
  next i%
  close #1

END SUB

' ---------------------------------------------------------------

SUB Load_state()

  open "SFGetFile" for input as #1: ' open standart Open dialog
  input #1,Mod0$:input #1,Mod1$:input #1,Mod2$:input #1,Mod3$
  input #1,Mod4$
  input #1,mo$: ' ********************************** k1,k2,k3,k4
  input #1,k1,k2,k3,k4
  input #1,dxdt$:input #1,dydt$:input #1,ssx$:input #1,ssy$
  input #1,axx$:input #1,axy$:input #1,ayx$:input #1,ayy$
  input #1,mo$: ' ******************************** A,B,difx,dify
  input #1,A,B,difx,dify
  input #1,mo$: ' **************************** ssx,ssy,Bcrt,Bcrs
  input #1,ssx,ssy,Bcrt,Bcrs
  input #1,mo$: ' ************************* t,dt,tolerance,n
  input #1,t,dt,tolerance,n
  input #1,mo$: ' *********************** tor,diagfactor,npi,npj
  input #1,tor,diagfactor,npi,npj
  input #1,mo$: ' **********************************************
  for i%=1 to npi
    for j%=1 to npj
      input #1,i,j,x(i%,j%),y(i%,j%)
    next j%
  next i%
  close #1

END SUB

' ---------------------------------------------------------------

END
