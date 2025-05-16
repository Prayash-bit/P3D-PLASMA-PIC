; Takes the output from vdist2dgyro_par.F90, which takes the p3d dump
; files and strips out parallel/perp^2 velocity distribution data, and
; lets IDL take a crack at it.  The result should be nice velocity
; distribution plots.  Based on vdist2d.pro and vdistgyro.pro

; PLEASE NOTE: These distribution functions are for p_perp^2 and
; p_perp.


vdext=''
print,'Enter the * in vd2dgyro.*.'
read,vdext
vdfile = 'vd2dgyro.'+vdext
vdparperpfile = 'vdiparperp.'+vdext

; Strip out the number of velocity bins by counting the lines in the
; file, subtracting off the lines containing other stuff.
spawn,'cat '+vdparperpfile+' | wc -l',nbins
nbins = round((-3 + sqrt(1+8l*nbins[0]))/4)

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
close,/all


; Read the 2-D distribution functions
piparperp = fltarr(2*nbins+1,nbins+1)
peparperp = fltarr(2*nbins+1,nbins+1)

openr,1,'vdiparperp.'+vdext
readf,1,piparperp
openr,2,'vdeparperp.'+vdext
readf,2,peparperp
close,/all

; Note: Bin 0 of the perpendicular distribution is half the value of
; trend extrapolated from higher bins.  My guess is that it is a
; by-product of the integration, but have not bothered to figure out
; the details.  If it bothers you, just apply the obvious correction
; factor.


; Vector of momentum bins.  Again note that the vertical axis is a bin
; of p_perp^2 and not p_perp.
xi = (-1.+2.*findgen(2*nbins+1)/(2*nbins))*vibyc
yi = findgen(nbins+1)/(nbins)*vibyc
xe = (-1.+2.*findgen(2*nbins+1)/(2*nbins))*vebyc
ye = findgen(nbins+1)/(nbins)*vebyc

close,1

end
