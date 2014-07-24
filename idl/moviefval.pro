;*********Function moviefval ************************* 
; This function is based on Mike's findval.  

; This function finds the value in a position vector, x, closest to xv
; and returns its index value.  It assumes the data are ordered. 

function moviefval,x,xv
  
  IF (min(xv) lt x(0)) THEN BEGIN
    print,"One of your values is too low.  Tsk, tsk."
    return,-1
  ENDIF
  IF (max(xv) gt x(n_elements(x)-1)) THEN BEGIN
    print,"One of your values is too big.  Loser."
    return,-1
  ENDIF
  
  index = intarr(n_elements(xv))
  FOR k = 0, n_elements(xv)-1 DO BEGIN  
    findxv = min(abs(x-xv(k)),minloc)
    index(k) = minloc  
  ENDFOR
  
; Make the output an array only if it has to be.  
  IF (n_elements(index) eq 1) THEN index = index(0)
  
  return,index
end

