; Takes the output from Andreas' program vdist, which takes the p3d
; dump files and strips out velocity distribution data, and lets IDL
; take a crack at it.  The result should be nice velocity distribution
; plots.

vdfile=''
print,'Enter the * in vd.*.'
read,vdfile
vdfile = 'vd.'+vdfile

; Strip out the number of velocity bins by counting the lines in the
; file and subtracting off the lines containing other stuff.  NEW:
; This is more complicated when the energy is added in.  Hence the
; more complicated formula.
spawn,'cat '+vdfile+' | wc -l',nbins
; Check to see if this version uses particle weights.
; This will accommodate both versions of vd.* files.
spawn,'grep '+'weighti '+vdfile+' | wc -l',boolweight
if fix(boolweight[0]) then begin
   nbins = (long(nbins(0))-24)/3
endif else begin
   nbins = (long(nbins(0))-18)/3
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
; arbitrary, but needs to be large enough to include the exponent.
readf,1,string
print,strcompress(string)
vibyc = float(strmid(string,strpos(string,':')+1,80))

; Maximum electron velocity over c.  Not needed right now.
readf,1,string
print,strcompress(string)
vebyc = float(strmid(string,strpos(string,':')+1,80))

; Maximum ion energy.  Not needed right now.
readf,1,string
print,strcompress(string)
emaxi = float(strmid(string,strpos(string,':')+1,80))

; Maximum electron energy.  Not needed right now.
readf,1,string
print,strcompress(string)
emaxe = float(strmid(string,strpos(string,':')+1,80))

; This could be done neater, but may be clearer this way.
if fix(boolweight[0]) then begin
  FOR i = 1,8 DO BEGIN
     readf,1,string
  ENDFOR
endif else begin
  FOR i = 1,2 DO BEGIN
     readf,1,string
  ENDFOR
endelse
   
; Read the distribution functions
idist = fltarr(4,nbins)
temp = fltarr(4)
FOR i = 0l,nbins-1 DO BEGIN
  readf,1,temp
  idist(*,i) = temp
ENDFOR

readf,1,string
readf,1,string
ienergy = fltarr(2,(nbins-1)/2+1)
temp = fltarr(2)
; Read the energy
FOR i = 0l,(nbins-1)/2 DO BEGIN
  readf,1,temp
  ienergy(*,i) = temp
ENDFOR

; Vector of velocity bins
xi = abs(idist(0,0))*(-1. + 2.*findgen(nbins)/(nbins-1))

; Andreas' code outputs individual distribution functions for each
; component.  Here I calculate the average value of the square of each
; and sum to get the mean squared velocity.

; Each column should total (nbins-1)/(2*c).  Ask Andreas why as I
; certainly do not know.
normix = total(idist(1,*))
normiy = total(idist(2,*))
normiz = total(idist(3,*))

; Get the average velocity to subtract off any streaming component.
vixavg = total(idist(0,*)*idist(1,*))/normix
viyavg = total(idist(0,*)*idist(2,*))/normiy
vizavg = total(idist(0,*)*idist(3,*))/normiz

vix2 = total((idist(0,*)-vixavg)^2*idist(1,*))/normix
viy2 = total((idist(0,*)-viyavg)^2*idist(2,*))/normiy
viz2 = total((idist(0,*)-vizavg)^2*idist(3,*))/normiz

vi2 = vix2+viy2+viz2

; Temperature is one-third mass times mean squared velocity.  
Ti = vi2/3.

; Do it all over again for electrons.
readf,1,string
readf,1,string

edist = fltarr(4,nbins)
temp = fltarr(4)
FOR i = 0l,nbins-1 DO BEGIN
  readf,1,temp
  edist(*,i) = temp
ENDFOR

readf,1,string
readf,1,string
eenergy = fltarr(2,(nbins-1)/2+1)
temp = fltarr(2)
; Read the energy
FOR i = 0l,(nbins-1)/2 DO BEGIN
  readf,1,temp
  eenergy(*,i) = temp
ENDFOR

xe = abs(edist(0,0))*(-1. + 2.*findgen(nbins)/(nbins-1))

normex = total(edist(1,*))
normey = total(edist(2,*))
normez = total(edist(3,*))

vexavg = total(edist(0,*)*edist(1,*))/normex
veyavg = total(edist(0,*)*edist(2,*))/normey
vezavg = total(edist(0,*)*edist(3,*))/normez

vex2 = total((edist(0,*)-vexavg)^2*edist(1,*))/normex
vey2 = total((edist(0,*)-veyavg)^2*edist(2,*))/normey
vez2 = total((edist(0,*)-vezavg)^2*edist(3,*))/normez

ve2 = vex2+vey2+vez2

; Electron temperature is not known without the mass ratio
Teoverm = ve2/3.

close,1

stop
end
