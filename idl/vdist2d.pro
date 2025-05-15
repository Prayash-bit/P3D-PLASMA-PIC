; Takes the output from Andreas' program vdist2d, which takes the p3d
; dump files and strips out velocity distribution data, and lets IDL
; take a crack at it.  The result should be velocity distributions.
; TCL: Added phase space distributions to the output of vdist2d
; Read them in here.

vdext=''
print,'Enter the * in vd2d.*.'
read,vdext
vdfile = 'vd2d.'+vdext
vdixyfile = 'vdixy.'+vdext

; Strip out the number of velocity bins in one dimension by counting
; the lines in a file.
spawn,'cat '+vdixyfile+' | wc -l',nbins
nbins = sqrt(1l*nbins(0))

IF (long(nbins)-nbins ne 0.) THEN BEGIN
  print,'There is a discrepancy in the number of velocity bins.'
  print,'Four shalt thou not count, nor either count thou two, excepting that thou then proceed to three. Five is right out.'
ENDIF 
nbins=long(nbins)

string=''
close,1
openr,1,vdfile
readf,1,string
readf,1,string
FOR i = 1,3 DO BEGIN
  readf,1,string
  print,strcompress(string)
ENDFOR

; Maximum ion velocity over c. Not needed right now.  The 80 is
; arbitrary, but needs to be large enough to include the exponent.
readf,1,string
print,strcompress(string)
vibyc = float(strmid(string,strpos(string,':')+1,80))

; Maximum electron velocity over c.  Not needed right now.
readf,1,string
print,strcompress(string)
vebyc = float(strmid(string,strpos(string,':')+1,80))

; read position bins
readf,1,string
print,string
xbin = float(strmid(strcompress(string),strpos(strcompress(string),':')+1,5))
xbin=long(xbin)
readf,1,string
print,string
ybin = float(strmid(strcompress(string),strpos(strcompress(string),':')+1,5))
ybin=long(ybin)
readf,1,string
print,string
zbin = float(strmid(strcompress(string),strpos(strcompress(string),':')+1,5))
zbin=long(zbin)


; read length of interest in position
readf,1,string
xlen=float(strmid(string,strpos(string,':')+1,80))
readf,1,string
ylen=float(strmid(string,strpos(string,':')+1,80))
readf,1,string
zlen=float(strmid(string,strpos(string,':')+1,80))

; read starting postion in x,y,z for defining position axes rx,ry,..
readf,1,string
xo=float(strmid(string,strpos(string,':')+1,80))
readf,1,string
yo=float(strmid(string,strpos(string,':')+1,80))
readf,1,string
zo=float(strmid(string,strpos(string,':')+1,80))

close,1

; Read the 2-D distribution functions
xyi = fltarr(nbins,nbins) & xye = xyi
xzi = xyi & xze = xyi
yzi = xyi & yze = xyi

openr,1,'vdixy.'+vdext
readf,1,xyi
openr,2,'vdixz.'+vdext
readf,2,xzi
openr,3,'vdiyz.'+vdext
readf,3,yzi
openr,4,'vdexy.'+vdext
readf,4,xye
openr,5,'vdexz.'+vdext
readf,5,xze
openr,6,'vdeyz.'+vdext
readf,6,yze
close,/all

; Vector of velocity bins
xi = (-1. + 2.*findgen(nbins)/(nbins-1))*vibyc
xe = (-1. + 2.*findgen(nbins)/(nbins-1))*vebyc

; Read the position-velocity distributions
xvxi = fltarr(xbin+1,nbins) & xvxe = xvxi
yvyi = fltarr(ybin+1,nbins) & yvye = yvyi
zvzi = fltarr(zbin+1,nbins) & zvze = zvzi

openr,1,'xvxdi.'+vdext
readf,1,xvxi
openr,2,'yvydi.'+vdext
readf,2,yvyi
openr,3,'zvzdi.'+vdext
readf,3,zvzi
openr,4,'xvxde.'+vdext
readf,4,xvxe
openr,5,'yvyde.'+vdext
readf,5,yvye
openr,6,'zvzde.'+vdext
readf,6,zvze
close,/all

; axis of position bins
rx = xo + findgen(xbin+1)/xbin*xlen
ry = yo + findgen(ybin+1)/ybin*ylen
rz = zo + findgen(zbin+1)/zbin*zlen

print,'*************************************'
print,'Enter the # of the df to plot or 0 for none.'
print,'1. Ion xy (xyi)   2. Ion xz (xzi)   3. Ion yz (yzi)'
print,'4. Elec. xy (xye)   5. Elec. xz (xze)   6. Elec. yz (yze)'
read,dfunc
dfunc=fix(dfunc)

IF (dfunc ne 0) THEN BEGIN

  print
  print,'*************************************'
  print,'What type of plot?'
  print,'1. Greyscale   2. Contour'
  read,ptype
  ptype=fix(ptype)

  CASE dfunc OF
    1: arr = xyi
    2: arr = xzi
    3: arr = yzi
    4: arr = xye
    5: arr = xze
    6: arr = yze 
    ELSE: BEGIN
      print,'What we have here is a failure to communicate.'
      stop
    ENDELSE
  ENDCASE
 
  IF (dfunc le 3) THEN axis = xi ELSE axis = xe

  CASE ptype OF
    1: BEGIN
      image2,arr,axis,axis, /aspect, title=vdext 
   
    END
    2: BEGIN
  
      contour,arr,axis,axis,nlevels=200, title=vdext 
  END


  ENDCASE
ENDIF
  
print,'***************************************'
print,''
print,'** Position-velocity distributions: xvxi, xvxe, yvyi, etc.'
print,'** Position axes are rx,ry,rz; velocity axes: xi,xe'
print,''
print,'****************************************'    


stop
end
