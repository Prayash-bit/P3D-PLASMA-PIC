; This program displays an image to the screen.  The title contains
; the maximum and minimum values of the array.

; My changes include adding comments, dealing with infinities in the
; array, and eliminating the window_scale option.  This last option is
; part of the original image_cont and is supposed to scale the window
; to the image.  Since I couldn't understand why that would be
; necessary (and, besides, the axes for small windows did not work
; correctly) I junked it.

pro image2, a, x, y,$
    NOASPECT = noaspect, INTERP = interp, CUBIC=cubic, title=title, $
    xtitle=xtitle,ytitle=ytitle,subtitle=subtitle,minvalue=minvalue,$
    maxvalue=maxvalue,xmargin=xmargin,ymargin=ymargin,nofft=nofft,$
    mirror=mirror,position=position,noerase=noerase,_EXTRA=extra
  
; CALLING SEQUENCE:
;	IMAGE2, A
;
; INPUTS:
;	A:  The two-dimensional array to display.
;
; KEYWORD PARAMETERS:
; NOASPECT: Set this keyword to ignore the image's aspect ratio.
;    Square pixels are assumed when not set.
;
; INTERP: Paraphrased from the poly_2d manual: Set this argument to 1
;    to perform bilinear interpolation. Set this argument to 0 to use
;    nearest-neighbor.  cubic is the default (for images larger than
;    the plot window).  For the linear case, (N=1), bilinear
;    interpolation requires approximately twice as much time as does
;    the nearest neighbor method.
;
; CUBIC: Default interpolation.  From the poly_2d page (this is only
;    the first paragraph; see real man page for more details): Set
;    this keyword to a value between -1 and 0 to use the cubic
;    convolution interpolation method with the specified value as the
;    interpolation parameter. Setting this keyword equal to a value
;    greater than zero specifies a value of -1 for the interpolation
;    parameter. Park and Schowengerdt (see reference below) suggest
;    that a value of -0.5 significantly improves the reconstruction
;    properties of this algorithm. Note that cubic convolution
;    interpolation works only with one- and two-dimensional arrays.
;
; NOFFT: Bypass the FFT calculation that tries to determine if image2
;    could be displaying a misleading image due to aliasing.
;
; EXTRA: Grab-bag; anything not recognized is put here and carried
;    through.
;
; MODIFICATION HISTORY:
;    DMS, May, 1988.
;    Mike Shay at various times modified this from image_cont
;    M. Swisdak added xmargin, ymargin keywords in June, 2002 
;    M. Swisdak commented, deleted window_scale, add infinities
;       October, 2002
;    M. Swisdak fixed bug in x/ymargin that occurred when no 
;       value was specified on the command line.  July, 2004
;    M. Swisdak: Changed aspect keyword to "noaspect" since I usually
;       want the aspect ratio to be correct. 2012 (?)
;    M. Swisdak: Changed from poly_2d to congrid in resizing command
;       because they seem to do the same thing, except congrid has 
;       better options.  Add the CUBIC keyword so that can be changed
;       at run-time, but make also make cubic convolution (with
;       cubic=-0.5) the default if nothing is specified (rather than
;       nearest neightbor).  Note that the /center and /minus_one
;       keywords are currently hard-coded into the congrid command and
;       cannot be changed 
;    M. Swisdak: Added the FFT code to check for and warn about
;       possible grid-scale noise.  This can be an issue when
;       decreasing the size of an image for display.  Easiest case is
;       decreasing by 0.5.  If grid scale (checkerboard) noise is
;       present it is possible for the new version to select
;       every-other grid point of the original and mask (nearly
;       completely) the presence of the noise.  The FFT is designed to
;       warn if it detects this. October, 2013.
;    M. Swisdak: (1) Modified FFT code to make it only check the
;       dimensions that could be a problem.  Used to check both and for
;       very extreme aspect ratios this could cause a problem. (2)
;       Trigger the noaspect keyword if the resulting image would be 3 or
;       fewer pixels in one direction. (3) Remove the minus_one option
;       from congrid since I do not understand it. (4)
;       Only use interpolation if down-sizing in both
;       directions.  This makes small arrays, e.g., [[0,1],[2,3]]
;       display correctly. (5) Change the code for setting defaults to
;       be simpler. (6) Add NOFFT keyword
;    M. Swisdak: Added mirror keyword to make max and min values have
;       same absolute value.  (Idea based on Joel Dahlin). March 2016.
;    M. Swisdak: Add position and noerase keyword functionality.  Not
;       fully tested, but seems to work properly.  April 2017.  
   
; Return to caller if an error occurs  
  on_error,2

; Check for a few things that could cause problems.  The reform takes
; care of rogue size 1 dimensions.
  a = reform(a)
  sz = size(a)
  if sz(0) ne 2 then message, 'Array is not 2D.'  

; Default to cubic convolution with cubic = -0.5
  if ( (n_elements(interp) le 0) and (n_elements(cubic) le 0) ) then $
     cubic = -0.5

  if total(finite(a)) eq 0 then message, $
    'Array contains no finite values.'  
; IDL's max and min function supposedly have a NaN option that
; excludes that value, but not infinities.  It actually excludes them
; all, so I have to play a little game here to discover where the
; array has NaN values.
  wh_ne_nan = where(finite(a,/NaN) eq 0)
  if n_elements(minvalue) le 0 then minvalue=min(a(wh_ne_nan))
  if n_elements(maxvalue) le 0 then maxvalue=max(a(wh_ne_nan))

; Fiddle around with the title format.  This does the same as sminmax
; in string.pro but now I do not need to include it.  As it stands
; this puts infinities in the title if they occur.  If that is not
; desired, this entire block can be moved to below the "Deal with the
; ..." block below where min and maxvalue are replaced with finite
; values.
  if size(a,/type) eq 1 then begin
    str_title = strcompress(string(fix(minvalue)),/remove_all)+'  '+$
      strcompress(string(fix(maxvalue)),/remove_all)
  endif else begin
    str_title = strcompress(string(minvalue),/remove_all)+'  '+$
      strcompress(string(maxvalue),/remove_all)
  endelse
  if n_elements(title) le 0 then title = str_title
  
  if n_elements(xtitle) le 0 then xtitle=''
  if n_elements(ytitle) le 0 then ytitle=''
  if n_elements(subtitle) le 0 then subtitle=''
; +1 added in following because need value at both ends of axis.
; For example, an axis of length 2 has three numbers on it.  
  if n_elements(x) le 0 then x=findgen(sz(1)+1)
  if n_elements(y) le 0 then y=findgen(sz(2)+1)
; Take care of possibility that x/y margin are not defined.  
  if n_elements(xmargin) le 0 then xmargin = !x.margin
  if n_elements(ymargin) le 0 then ymargin = !y.margin
  
; Define an array, ba, that I can work with in the case that the input
; contains infinities or NaNs.  Byte arrays can't contain such values
; so they're excluded.  For a's that are non-byte, ba will be later be
; converted to a byte array.
  if size(a,/type) ne 1 then ba = a
  
; Announce before infinity stuff, if applicable  
  if minvalue eq maxvalue then $
    message,'Minimum and maximum values of image are the same.',continue=1
  
; Deal with the case where an array contains infinities or NaNs.
  if minvalue eq -!values.f_infinity  then begin
    mininf = where(a eq -!values.f_infinity,complement = notmininf)
    minvalue = min(a(notmininf),/NaN)
    ba(mininf) = minvalue
    print,'Values of negative infinity replaced with next lowest value.'
  endif
  if maxvalue eq !values.f_infinity  then begin
    maxinf = where(a eq !values.f_infinity,complement = notmaxinf)
    maxvalue = max(a(notmaxinf),/NaN)
    ba(maxinf) = maxvalue
    print,'Values of positive infinity replaced with next highest value.'
  endif
  if total(finite(a,/NaN)) ne 0 then begin
    locnan = where(finite(a,/NaN) eq 1)
    ba(locnan) = 0.5*(minvalue+maxvalue)
    print,'Values of NaN replaced with average of max and min value.'
  endif

; Find number of colors.  Maximum --- for speed? --- is 256.
  ncol = !d.n_colors
  if (ncol gt 256) then ncol=256  
  
; Construct byte array, scaled to correct number of colors. 
  if size(a,/type) eq 1 then begin 
    ba = bytscl(a,top=ncol-1)
  endif else begin
    if n_elements(mirror) ne 0 then begin
      maxvalue = max(abs([maxvalue,minvalue]))
      minvalue = -maxvalue
; Since the min and max used to make the color table is not the same
; as the min and max printed in the title, print these to screen.
      print,'Min and max used for color table:',minvalue,maxvalue
    endif
    if maxvalue eq minvalue then ba = 0*ba+minvalue $
    else $
; As pointed out by Joel Dahlin, this is needed for minvalue and
; maxvalue keywords to work correctly.
      ba = ba < maxvalue & ba = ba > minvalue
      ba = (1.*ncol - 1.)*(1.*ba - 1.*minvalue)/(1.*maxvalue - 1.*minvalue)
      ba = byte(ba)
  endelse

;Set window size. Even though nothing is plotted, this needs to be
;here to define the plot window plus the xmargin and ymargin keywords.
;Otherwise tv gets its knickers in a wad.

; MS: Add position keyword functionality.  This seems to work, but its
; interactions with other keywords has not been fully tested.
  if (n_elements(position) eq 0) then begin
    plot,[[0,0],[1,1]],/nodata,xstyle=4,ystyle=4,$
      xmargin=xmargin,ymargin=ymargin,noerase=noerase
  endif else begin
    plot,[[0,0],[1,1]],/nodata,xstyle=4,ystyle=4,$
      position=position,noerase=noerase
  endelse

; Get size of window in device units  
  px = !x.window * !d.x_vsize
  py = !y.window * !d.y_vsize
  swx = px(1)-px(0)
  swy = py(1)-py(0)

; Image size 
  six = float(sz(1))
  siy = float(sz(2))

; Ratio of aspect ratios  
  f = (six/siy) / (swx/swy)

; Keep image aspect ratio?  
  if not(keyword_set(noaspect)) then begin
    if f ge 1.0 then swy = swy / f else swx = swx * f 
; Check: If size of picture would be smaller than 3 pixels in some
; direction, print diagnostic message and revert to noaspect.
    if (min([swx,swy]) lt 3) then begin
      print
      print,'*** Aspect ratio too extreme to be displayed properly'
      print,'*** in current window.  Switching to /noaspect option.'
      print
      if f ge 1.0 then swy = swy*f else swx = swx/f
    endif
  endif 



; Check to see if grid-scale noise might be present (and masked by
; viewing at smaller resolution than the original image)by looking at
; the FFT. The masking only occurs when the scaling factors are near
; integers.  The thresholds on the FFT (factor of 10^2) and
; "how close to an integer" (5 percent) are arbitrary.

; First check to see if: (1) The image is being made smaller and (2)
; The decrease is within a threshold of an integer.
  
; Do this separately for the x and y directions to avoid issues when
; the grid is massively expanded (i.e., the opposite of the problem
; case).
  xasp = six/swx & yasp = siy/swy

  if (n_elements(nofft) le 0) then begin
    if ( (xasp gt 1 and (abs(round(xasp)/(xasp) - 1.) lt 0.05) ) $
      or (yasp gt 1 and (abs(round(yasp)/(yasp) - 1.) lt 0.05) )) $
      then begin

      fft_issue_detected = 0 
; The floor eliminates errors from the alog10 without (I hope!)
; causing other problems.
      fftba = alog10(abs((fft(ba))^2)+1.d-10)
      meanfft = mean(fftba)
      chkptx = sz(1)/2 & chkpty = sz(2)/2
    
; Repeating this evaluation seems incredibly sloppy, but doing it this
; way means: (1) Only the problem coordinates are evaluated and (2)
; The FFT is only done if necessary.

; Check the FFT for large noise signals.  chkptx/y are at the true grid
; scale, but if we reduce by more than a factor of 2 it is possible
; that noise at twice gridscale, etc. may be skipped.  Hence
; the " -( round(xasp) - 1 )" bit.
      if ( xasp gt 1 and (abs(round(xasp)/(xasp) - 1.) lt 0.05) ) then begin
        if ( max(fftba(chkptx - round(xasp)+1:chkptx,0)) $
            gt (meanfft+2) ) then begin
          fft_issue_detected = 1
        endif
      endif
      if ( yasp gt 1 and (abs(round(yasp)/(yasp) - 1.) lt 0.05) ) then begin
        if ( max(fftba(0,chkpty - round(yasp)+1:chkpty)) $
            gt (meanfft+2) ) then begin
          fft_issue_detected = 1
        endif
      endif
      if (fft_issue_detected) then begin
        print
        print,'*** Small-scale signal detected that may have been'
        print,'*** discarded by using a window smaller than the image.'
        print,'*** image2 may not be reliable.'
        print
      endif
    endif
  endif

; tv an image to the display.  For places with scalable pixels
; (Postscript) take advantage of them; otherwise resample the image so
; that it fits in the window.
  if (!d.flags and 1) ne 0 then begin
    tv,ba,px(0),py(0),xsize = swx, ysize = swy, /device
  endif else begin
; Only do interpolation if down-sizing an image in both directions.
    if ( (xasp gt 1) and (yasp gt 1)) then begin
      tv,congrid(ba,swx,swy,/center,cubic=cubic,interp=interp), $
         px(0),py(0)
    endif else begin
      tv,congrid(ba,swx,swy,/center), $
         px(0),py(0)
    endelse
  endelse

; The brightest color  
  mx = ncol-1
  colors = [mx,mx,mx,0,0,0]
  
; Invert line colors for Postscript  
  if !d.name eq 'PS' then colors = mx-colors

; Add the axes and other nice stuff.
  plot,[0,1],[0,1],/nodata,/noerase,xstyle=1,ystyle=1,$
    pos = [px(0),py(0),px(0)+swx,py(0)+swy],/dev,$
    xtitle=xtitle,ytitle=ytitle,title=title,subtitle=subtitle,$
    xrange=[x(0),x(n_elements(x)-1)],yrange=[y(0),y(n_elements(y)-1)],$
    _EXTRA = extra

return
end
