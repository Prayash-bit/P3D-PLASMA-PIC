; Takes the output from vdistgyro_par.F90, which takes the p3d
; dump files and strips out parallel/perp velocity distribution data,
; and lets IDL take a crack at it.  The result should be nice velocity
; distribution plots.  Based on vdist.pro

vdfile=''
print,'Enter the * in vdgyro.*.'
read,vdfile
vdfile = 'vdgyro.'+vdfile

; Strip out the number of velocity bins by counting the lines in the
; file, subtracting off the lines containing other stuff.
spawn,'cat '+vdfile+' | wc -l',nbins
; Check to see if this version uses particle weights.  This will
; accommodate both versions of vd.* files.
spawn,'grep '+'weighti '+vdfile+' | wc -l',boolweight
if fix(boolweight[0]) then begin
   nbins = (long(nbins(0))-21)/14
endif else begin
   nbins = (long(nbins(0))-15)/14+1
endelse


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
; arbitrary, but needs to be large enough to read the exponent.
readf,1,string
print,strcompress(string)
vibyc = float(strmid(string,strpos(string,':')+1,80))

; Maximum electron velocity over c.  Not needed right now.
readf,1,string
print,strcompress(string)
vebyc = float(strmid(string,strpos(string,':')+1,80))

if fix(boolweight[0]) then begin
   for i = 1,8 do begin
      readf,1,string
   endfor
endif else begin
  readf,1,string
  readf,1,string 
endelse

; Read the distribution functions
ivpardist = fltarr(2,2*nbins-1)
temp = fltarr(2)
FOR i = 0l,2*nbins-2 DO BEGIN
  readf,1,temp
  ivpardist(*,i) = temp
ENDFOR

readf,1,string
ivperpdist = fltarr(2,nbins)
temp = fltarr(2)
; Read the energy
FOR i = 0l,nbins-1 DO BEGIN
  readf,1,temp
  ivperpdist(*,i) = temp
ENDFOR

readf,1,string
ippardist = fltarr(2,2*nbins-1)
temp = fltarr(2)
FOR i = 0l,2*nbins-2 DO BEGIN
  readf,1,temp
  ippardist(*,i) = temp
ENDFOR

readf,1,string
ipperpdist = fltarr(2,nbins)
temp = fltarr(2)
; Read the energy
FOR i = 0l,nbins-1 DO BEGIN
  readf,1,temp
  ipperpdist(*,i) = temp
ENDFOR

readf,1,string
imudist = fltarr(2,nbins)
temp = fltarr(2)
; Read the energy
FOR i = 0l,nbins-1 DO BEGIN
  readf,1,temp
  imudist(*,i) = temp
ENDFOR

; Vector of velocity bins
xi = abs(ivpardist[0,0])*(-1. + 2.*findgen(2*nbins-1)/(2*nbins-2))

; Do it all over again for electrons.
readf,1,string
readf,1,string

evpardist = fltarr(2,2*nbins-1)
temp = fltarr(2)
FOR i = 0l,2*nbins-2 DO BEGIN
  readf,1,temp
  evpardist(*,i) = temp
ENDFOR

readf,1,string
evperpdist = fltarr(2,nbins)
temp = fltarr(2)
; Read the energy
FOR i = 0l,nbins-1 DO BEGIN
  readf,1,temp
  evperpdist(*,i) = temp
ENDFOR

eppardist = fltarr(2,2*nbins-1)
temp = fltarr(2)
FOR i = 0l,2*nbins-2 DO BEGIN
  readf,1,temp
  eppardist(*,i) = temp
ENDFOR

readf,1,string
epperpdist = fltarr(2,nbins)
temp = fltarr(2)
; Read the energy
FOR i = 0l,nbins-1 DO BEGIN
  readf,1,temp
  epperpdist(*,i) = temp
ENDFOR

readf,1,string
emudist = fltarr(2,nbins)
temp = fltarr(2)
; Read the energy
FOR i = 0l,nbins-1 DO BEGIN
  readf,1,temp
  emudist(*,i) = temp
ENDFOR

xe = abs(evpardist[0,0])*(-1. + 2.*findgen(2*nbins-1)/(2*nbins-2))

; Transform from eperp distribution function to 1-D equivalent (so it
; can be compared with epar).  This assumes gyrotropy.  
evperpx = evperpdist & epperpx = epperpdist
vector = reform(evperpdist[0,*])
evperpx[0,*] = vector & epperpx[0,*] = vector
eps = 1

; MS: BUG FOUND HERE.  I THINK VECTOR[EPS] SHOULD BE WITHIN THE SQUARE
; ROOT SIGN.

for i = 0,nbins-1-eps do begin
  evperpx[1,i] = total(evperpdist[1,(i+eps):-1]/sqrt(evperpdist[0,(i+eps):-1]^2 - $
          vector[i]^2)) + evperpdist[1,i]*sqrt(vector[eps]*2./vector[i])
  epperpx[1,i] = total(epperpdist[1,(i+eps):-1]/sqrt(epperpdist[0,(i+eps):-1]^2 - $
          vector[i]^2)) + epperpdist[1,i]*sqrt(vector[eps]*2./vector[i])
endfor
evperpx[1,0] = evperpx[1,1]
epperpx[1,0] = epperpx[1,1]

; Normalize to 0.5 to better compare to epar (which is 2-sided)
evperpx[1,*] = evperpx[1,*]*0.5/total(evperpx[1,*])
epperpx[1,*] = epperpx[1,*]*0.5/total(epperpx[1,*])

close,1

end
