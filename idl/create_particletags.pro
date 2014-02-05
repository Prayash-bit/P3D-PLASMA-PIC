; This program takes the output of findtags_par.F90 (a file with particle
; tags and positions within a certain energy range at a certain
; location from _each_ processor) and merges them.  The output is a
; particle_tags.txt that can be used by p3d.F90 to track particles on
; a subsequent run, if desired.

; MS: An earlier version of this process used the file exenergy_par.
; However, that name was not very descriptive and was later changed.

print,'This code assumes 16 processors were used to analyze the dumpfiles.'
print,'(The number is set in exfindtags_par.)'
print,'If a different number were used, adjustments must be made.'

; Total number of particles in all files.
spawn, 'cat par_findtags* | wc -l',n_totparticles
tag=lon64arr(n_totparticles)
mass = intarr(n_totparticles)
charge = intarr(n_totparticles)
kinen = fltarr(n_totparticles)
rv = fltarr(6,n_totparticles)

initial_ind = 0ll
foo1 = 1ll
foo2 = intarr(2)
foo3 = fltarr(1)
foo4 = fltarr(6)

close,/all
; MS: The individual spawn commands are slow, but this code does not
; need to be particularly fast.
for i=0,15 do begin
  idno = strtrim(100+i,2)
  print,'Reading file from processor ',i,'.'
  input_file = 'par_findtags'+idno
  spawn, 'wc -l <'+input_file,nlines
  nlines=(fix(nlines[0],type=3))

  lun = i+1
  openr,lun,input_file
  for j=initial_ind+0, initial_ind+nlines-1 do begin
    readf,lun,foo1,foo2,foo3,foo4
    tag[j] = foo1
    mass[j] = foo2[0]
    charge[j] = foo2[1]
    kinen[j] = foo3
    rv[*,j] = foo4
  endfor
  initial_ind = initial_ind + nlines
endfor
close,/all

print
print,'All particles found by findtags_par.F90 are loaded into rv.'
print

ion_locs = where(tag gt 0,nions)
ele_locs = where(tag lt 0,nelecs)
print
if (nions ne 0) then begin
  iorder = reverse(sort(kinen[ion_locs]))
  print,nions,' ions present.'  
endif else begin
  print, 'There are no ions present!'
endelse
if (nelecs ne 0) then begin
  eorder = reverse(sort(kinen[ele_locs]))
  print,nelecs,' electrons present.'  
endif else begin
  print, 'There are no electrons present!'
endelse
print

print,'**********************' 
print,'About to create particle_tags.txt.'
print,'Particles have been sorted in order of decreasing findtags'
print,'p3d has a hard-coded limit ot 1000 total particles.'
print
print,'You want how many of the most energetic ions?'
read, listi, format='(I)'
print, 'You want how many of the most energetic electrons?'
read, liste, format='(I)'
listi=floor(listi)
liste=floor(liste)

if (listi+liste gt 1000) then begin
  print, 'WARNING!'
  print, 'Total number of particles that you are tracking is greater than 1000.'
  print, 'You may need to chage a hard limit set in modules.F90.'
endif

; If fewer particles than requested, note it.
if (listi gt nions) then begin
  print, 'Only ', strtrim(nions,2), ' energetic ions found.'
  listi = listi < nions
endif
if (liste gt nelecs) then begin
  print, 'Only ', strtrim(nelecs,2), ' energetic electrons found.'
  liste = liste < nelecs
endif

lun = 7
openw, lun, 'particle_tags.txt'
if (listi+liste eq 0) then begin
  printf, lun, 'allocate (poi(1))'
  printf, lun, 'poi(1)= 0'
endif else begin
  printf, lun, 'allocate (poi(',strtrim(listi+liste,2),'))'
  if (listi gt 0) then begin
    for k=0L,listi-1 do begin
      printf,lun, 'poi(',strtrim(k+1,2),')=', tag[ion_locs[iorder[k]]]
    endfor
  endif
  if (liste gt 0) then begin
    for k=0L, liste-1 do begin
      printf,lun, 'poi(',strtrim(listi+k+1,2),')=',tag[ele_locs[eorder[k]]]
    endfor
  endif
endelse

close, lun
print, 'Created file particle_tags.txt!'

end
