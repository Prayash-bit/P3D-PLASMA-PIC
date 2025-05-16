; Takes the output from the program vdist3d, which takes the p3d
; dump files and strips out velocity distribution data, and lets IDL
; take a crack at it.  The result should be velocity distributions.

vdext=''
print,'Enter the * in vd3d.*.'
read,vdext
vdfile = 'vd3d.'+vdext
vdifile = 'fi_xyz.'+vdext

; Strip out the number of velocity bins in one dimension by counting
; the lines in a file.
spawn,'cat '+vdifile+' | wc -l',nbins
nbins = (1l*nbins[0])^(1/3.)

;IF (fix(nbins)-nbins ne 0.) THEN BEGIN
;  print,'There is a discrepancy in the number of velocity bins.'
;  print,'Four shalt thou not count, nor either count thou two,
;  excepting that thou then proceed to three. Five is right out.'
;ENDIF 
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

; Maximum ion velocity over c. Not needed right now.
readf,1,string
print,strcompress(string)
vibyc = float(strmid(string,strpos(string,':')+1,8))

; Maximum electron velocity over c.  Not needed right now.
readf,1,string
print,strcompress(string)
vebyc = float(strmid(string,strpos(string,':')+1,8))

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
xlen=float(strmid(string,strpos(string,':')+1,8))
readf,1,string
ylen=float(strmid(string,strpos(string,':')+1,8))
readf,1,string
zlen=float(strmid(string,strpos(string,':')+1,8))

; read starting postion in x,y,z for defining position axes rx,ry,..
readf,1,string
xo=float(strmid(string,strpos(string,':')+1,8))
readf,1,string
yo=float(strmid(string,strpos(string,':')+1,8))
readf,1,string
zo=float(strmid(string,strpos(string,':')+1,8))

close,1

; Read the 3-D distribution functions
fi_xyz = fltarr(nbins,nbins,nbins) & fe_xyz = fi_xyz

openr,1,'fi_xyz.'+vdext
readf,1,fi_xyz
openr,2,'fe_xyz.'+vdext
readf,2,fe_xyz
close,/all

; Vector of velocity bins
xi = (-1. + 2.*findgen(nbins)/(nbins-1))*vibyc
xe = (-1. + 2.*findgen(nbins)/(nbins-1))*vebyc

;print,'*************************************'
;print,'Enter the number of the desired distribution function.'
;print,'1. Ion xyz (fi_xyz)   2. Electron xyz (fe_xyz)'
;read,dfunc
;dfunc=fix(dfunc)
;
;IF (dfunc eq 1) THEN axis = xi ELSE axis = xe


print,'*************************************'
print,'Ions are stored in fi_xyz, electrons in fe_xyz.'
print,'Velocity axes are xi and xe.'

stop
end
