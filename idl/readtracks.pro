; This program reads all of the output files from particle tracking
; found in the current directory into an array for further analysis.
; Commands are duplicated for ion and electrons. Smarter code would do
; it once in a subroutine that gets called twice.

; Find the total number of ion and electron files
; Check existence.
ionexist = file_test('*ion.data')
eleexist = file_test('*elec.data')

; How many files?
IF ionexist eq 1 THEN spawn, 'ls *ion.data',ionfiles
IF eleexist eq 1 THEN spawn, 'ls *elec.data',elefiles
n_ions = n_elements(ionfiles)
n_eles = n_elements(elefiles)

; Find the number of lines in the first ion file.  Assume number is
; the same for each.
IF (ionexist eq 1) THEN BEGIN
  n_ionlines = 0
  spawn,' wc -l < `ls *ion.data | head -n 1`',n_ionlines
  n_ionlines = total(fix(n_ionlines),/integer)
  print,'Ion files contain ',strcompress(n_ionlines,/remove_all),$
        ' lines of data.'
ENDIF
IF (eleexist eq 1) THEN BEGIN
  n_elelines = 0
  spawn,' wc -l < `ls *elec.data | head -n 1`',n_elelines
  n_elelines = total(fix(n_elelines),/integer)
  print,'Electron files contain ',strcompress(n_elelines,/remove_all),$
        ' lines of data.'
ENDIF

IF (ionexist eq 1) THEN BEGIN
  print,'Reading ion files.'
  iondata = fltarr(6,n_ionlines,n_ions)
  foo = fltarr(6,n_ionlines)
  FOR i=0,n_ions-1 DO BEGIN
    lun = i+1
    openr,lun,ionfiles[i]
    readf,lun,foo
  iondata[*,*,i] = foo
  ENDFOR
  close,/all
ENDIF

IF (eleexist eq 1) THEN BEGIN
  print,'Reading electron files.'
  eledata = fltarr(6,n_elelines,n_eles)
  foo = fltarr(6,n_elelines)
  FOR i=0,n_eles-1 DO BEGIN
    lun = i+1
    openr,lun,elefiles[i]
    readf,lun,foo
    eledata[*,*,i] = foo
  ENDFOR
  close,/all
ENDIF

end
