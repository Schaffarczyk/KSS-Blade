c--------------------------------------------------
c
      subroutine improveTWIST
c	
c     2022 May  23: twist limiter changed
c     2022 June 14: implementation of Jens' 
c     Oct 2026: abem/apbem are interpolated from the BEM stations
c               rbem(:) to the design stations rsecsp(:) (they differ
c               when rroot > 0); linearisation of
c               tan(phi) = (1-a)/(tsr_loc (1+a')) now includes cos^2(phi)
c
c--------------------------------------------------
      use mem
c
      real ab1,ab2, rr, x, ai, api, w, tsrl, tphi, c2phi, da, dphi
      real aopt
      integer i, nt, kb
c
      write(*,*)'START improve TWIST *********'
c
      nt = nsec
c
c     use from BEM: d phi = -cos^2(phi)/(tsr_loc (1+ a')) d a
c
      write(*,100)'r','a-bem','da','dphi'
c
      do i =1,nt
         rr = rsecsp(i)
         x  = rr/rtip
c
c        induction of the last BEM run at rr (linear, clamped at ends)
c
         if (rr .le. rbem(1)) then
            ai  = abem(1)
            api = apbem(1)
         else if (rr .ge. rbem(nsec)) then
            ai  = abem(nsec)
            api = apbem(nsec)
         else
            kb = 1
            do while (rbem(kb+1) .lt. rr)
               kb = kb + 1
            end do
            w   = (rr - rbem(kb))/(rbem(kb+1) - rbem(kb))
            ai  = (1.-w)*abem(kb)  + w*abem(kb+1)
            api = (1.-w)*apbem(kb) + w*apbem(kb+1)
         end if
c
         da     = aopt(DesSchema,x) - ai
         tsrl   = tsr*rr/rtip
         tphi   = (1.-ai)/(tsrl*(1.+api))
         c2phi  = 1./(1.+tphi*tphi)
         dphi   = -c2phi*da/(tsrl*(1.+api))
         dphi   = 180.*dphi/pi
c
c        2022 06 17: no negative twist change
c
         if(dphi.lt.0.)dphi=0.
         twistsp(i)= twistsp(i) + dphi
c
c        25 05 2022: mintwist arbitrarily set to -7 deg
c
         if(twistsp(i).lt.-7.)twistsp(i) = -7.
         write(*,101)rsecsp(i),ai,da,dphi
      end do
      write(*,*)
c
C     update SPLINE INTERPOLATION data 
c
      AB1=(twistsp(2) -twistsp(1   ))/(rsecsp(2) -rsecsp(1))
      AB2=(twistsp(Nt)-twistsp(Nt-1))/(rsecsp(Nt)-rsecsp(Nt-1))
      CALL SPLINE(rsecsp,twistsp,Nt,AB1,AB2,twistS)
c
      write(*,*)'END improve TWIST *********'
c
100	format(4a12)
101	format(4f12.6)
c
      return
      end
c
c----------------------------------------------------------------------
	subroutine ThickPrep(filename)
c----------------------------------------------------------------------
c
	use mem
	character*30 filename
c
      Intemp  = 19
c     Oct 2026: status 'old' -> clear error if the file is missing
      OPEN(UNIT=intemp,FILE=filename,Form='formatted',status='old')
      irth = 1
      write(*,'(2a10)')'R','Thick'
99    read(intemp,*,END=98,ERR=98)dthr(irth),dthth(irth)
	  write(*,'(2f10.4)')dthr(irth),dthth(irth)
         irth = irth+1
         goto 99
98    Close(UNIT=intemp)
      irth = irth-1
      write(*,*)'From ',trim(filename),' : ',irth,' data read'
      if (irth .lt. 2) then
         write(*,*)'thickness distribution: >= 2 points needed'
         stop
      end if
c
      AB1=(dthth(2)   - dthth(1))     /(dthr(2)   -dthr(1))
c     Oct 2026: denominator was dthr(irth)-dthth(irth-1) (typo)
      AB2=(dthth(irth)- dthth(irth-1))/(dthr(irth)-dthr(irth-1))
      CALL SPLINE(dthr,dthth,irth,AB1,AB2,dthsp)
c
      write(*,*)'thickness spline GENERATED'
c
	return
	end
c
c--------------------------------------------------
c
      subroutine smoothTWIST
c	
      use mem
c
      real ab1,ab2
c
      write(*,*)'routine SMOOTH TWIST *********'
c
      nt = nsec
c
c     smooth twist
c
      call Bezier(twistsp,twistspsm,nt)
c
      do i =1,nt
         twistsp(i)=twistspsm(i)
      end do
c
C     prepare SPLINE INTERPOLATION of smoothed chord
c
      AB1=(twistsp(2) -twistsp(1   ))/(rsecsp(2) -rsecsp(1))
      AB2=(twistsp(Nt)-twistsp(Nt-1))/(rsecsp(Nt)-rsecsp(Nt-1))
      CALL SPLINE(rsecsp,twistsp,Nt,AB1,AB2,twistS)
c
      return
      end
c
c---------------------------------------------------------------
c       design Mode: Betz chord and twist distribution 
c---------------------------------------------------------------
c
c------------------------------------------------------------------------
c------------------------------------------------------------------------
c       Analyse given blade from BlaDes.in
c
c------------------------------------------------------------------------
	subroutine Analysis
c------------------------------------------------------------------------
c     Oct 2026: robust reading of BlaDes.in for any blade type
c       - any number of header/comment lines (a line is data if it
c         starts with three numbers)
c       - 5 columns: r, twist, chord, airfoil, out-of-plane deflection
c         4 columns: r, twist, chord, airfoil -> deflection = 0 (planar)
c       - tabs and Windows line ends (CR) are accepted
c       - warnings for unknown airfoil names and non-increasing r
c------------------------------------------------------------------------
      use mem
c
      character*200 line
      character*100 pname
      real rv, tv, cv, ov, zmax
      integer ios, nhead, ic, i, j
c
      write(*,*)
      write(*,*) '***************************************'
      write(*,*) 'routine BLADE ANALYSIS ****************'
c
      NIN   = './BlaDes.in'
      IOIN   = 10
      OPEN(UNIT=IOIN, FILE=NIN, FORM='FORMATTED',STATUS='OLD')
C
      write(*,787)'Blade description from ',NIN
      write(*,786)'r-sec','twist','chord','airfoil name','oop-defl.'
786   format(3a14,2x,a14,2x,a10)
787   format(2a25)
c
c     2021 Nov 25:   iprno must be consitent with names
c     -> BlaDes and Prothick have to be "synchronous"
c
      Nd    = 0
      nhead = 0
 20   READ(IOIN,'(a)',END=21) line
c
c     tabs and carriage returns -> blanks
c
      do ic = 1, len(line)
         if (ichar(line(ic:ic)).eq.9 .or. ichar(line(ic:ic)).eq.13)
     +      line(ic:ic) = ' '
      end do
      if (len_trim(line) .eq. 0) goto 20
c
c     5 columns (with deflection), else 4 columns (planar blade)
c
      ov = 0.
      read(line,*,iostat=ios) rv, tv, cv, pname, ov
      if (ios .ne. 0) then
         ov = 0.
         read(line,*,iostat=ios) rv, tv, cv, pname
      end if
c
c     not a data line: header or comment
c
      if (ios .ne. 0) then
         nhead = nhead + 1
         goto 20
      end if
c
      if (Nd .ge. 200) then
         write(*,*)'BlaDes.in: more than 200 stations, rest ignored'
         goto 21
      end if
      Nd = Nd + 1
      rsecsp(nd)    = rv
      twistsp(nd)   = tv
      chsp(nd)      = cv
      namedesin(nd) = pname
      oopdefsp(nd)  = ov
      Write(*,'(3f14.4,2x,a14,2x,f10.4)') rsecsp(nd),
     + twistsp(nd), chsp(nd), namedesin(nd), oopdefsp(nd)
      goto 20
C
 21   close(ioin)
      ndes = nd
      write(*,*)nd,' lines of blade description read, ',
     +          nhead,' header/comment lines skipped'
      if (nd .lt. 4) then
         write(*,*)'BlaDes.in: at least 4 stations are needed - STOP'
         stop
      end if
c
c     radius must increase strictly (spline / binary search)
c
      do i = 2, nd
         if (rsecsp(i) .le. rsecsp(i-1)) write(*,*)
     +      'WARNING BlaDes.in: r not increasing at line ',i
      end do
c
c     deflection summary
c
      zmax = 0.
      do i = 1, nd
         zmax = max(zmax, abs(oopdefsp(i)))
      end do
      if (zmax .eq. 0.) then
         write(*,*)'out-of-plane deflection: none (planar blade)'
      else
         write(*,'(a,f8.3,a)')' out-of-plane deflection: max |z| = ',
     +      zmax,' m'
      end if
c
c     add glopitch to twist
c
      do i =1,nd
         twistsp(i) =twistsp(i) + glopitch
      end do	     
c
c     check that all profile names are specified 
c     (iprno = 0: name not in ProThick.in. Note: the polars used in BEM
c      are chosen from the thickness distribution ThickDis.in)
c
      do i = 1, nd
         iprno(i) = 0
         do j = 1,nopr
            if (namedesin(i).eq.namepr(j)) iprno(i) = j
         enddo
         if (iprno(i) .eq. 0) write(*,*)'WARNING airfoil ',
     +      trim(namedesin(i)),' (BlaDes.in) not in ProThick.in'
      end do
c
C     prepare SPLINE INTERPOLATION of blade data 
c
c     chord
c
      AB1 =  (chsp( 2) -chsp(1   ))/(rsecsp( 2)-rsecsp(   1))
      AB2 =  (chsp(Nd)- chsp(Nd-1))/(rsecsp(Nd)-rsecsp(Nd-1))
      CALL SPLINE(rsecsp,chsp,Nd,AB1,AB2,chS)
      write(*,*)'spline for chord done'
c
c     oopdef (updated by APS & Bhima on 26.05.2026)
c
      AB1 =  (oopdefsp( 2)-oopdefsp(1  ))/(rsecsp(2)-rsecsp(1))
      AB2 =  (oopdefsp(Nd)-oopdefsp(Nd-1))/(rsecsp(Nd)-rsecsp(Nd-1))
      CALL SPLINE(rsecsp,oopdefsp,Nd,AB1,AB2,oopdefS)
      write(*,*)'spline for oopdefS done'
c
c     twist
c
      AB1 =  (twistsp(2)-twistsp(1  ))/(rsecsp(2)-rsecsp(1))
      AB2 =  (twistsp(Nd)-twistsp(Nd-1))/(rsecsp(Nd)-rsecsp(Nd-1))
      CALL SPLINE(rsecsp,twistsp,Nd,AB1,AB2,twistS)
      write(*,*)'spline for twist done'

      write(*,*)'Blade BLADE ANALYSIS done'
      write(*,*)
      return
      end
c
c---------------------------------------------------------------
c       design Mode: Betz chord and twist distribution 
c---------------------------------------------------------------
c
c---------------------------------------------------------------
	subroutine Design
c---------------------------------------------------------------
c
	use mem
	character*4 prdname
c
        write(*,*)'Routine DESIGN   *******************'
c
        IOUT  = 11
        ioutd = 12
        nout  = "des.out"
        noutd = "BlaDes.out"
C
        OPEN(UNIT=Iout, FILE=Nout, FORM='FORMATTED',STATUS='unknown')
        OPEN(UNIT=Ioutd,FILE=Noutd,FORM='FORMATTED',STATUS='unknown')
c
	write(*,'(6a12)')
     +  'rsec','twist','chord','thick','cldes','aoades'
	write(iout,'(6a12)')
     +  'rsec','twist','chord','thick','cldes','aoades'
	write(ioutd,'(4a12)')
     +  'r','Twist','Chord','Pr-Name'
c
c       define blade (chord, twist) for nsec equal sections
c
        dr   = rtip/float(nsec)
c
	do i = 1,nsec
c
c          radius of section
c
	   rloc = 0.5*dr +(i-1)*dr
	   rsecsp(i)  = rloc
c
           rr = rloc/rtip
c
c          look for local thickness
c
	   thloc = thicksp(rr)
c
c          find profile of closest thickness 
c
	   do k =1,nopr
	      if (thloc.lt.prothick(k))then
                continue
              else
                indpro = k
                goto 321
              endif
           end do
c
c	  write(*,*)'****** indpro ',indpro
321          if (indpro.lt.2)indpro=2
c
           dth       = prothick(indpro)-prothick(indpro-1)
    	   x         = (prothick(indpro)-thloc)/dth
c
c          angle of attack
c
           aoades    = x*optaoa(indpro-1)+(1.-x)*optaoa(indpro)
c
c----------------------------------------------------------------------
	   aoadesmin = 0.
c----------------------------------------------------------------------
	   aoades    = max(aoades,aoadesmin)
c
c          define twist
c
	   tsrloct     = om*rloc/vwinda
c
c          get aoa = flow angle - twist
c
c----------------------------------------------------------------------
	   twmin = -5.
c--------------------------------------------------------------------
           twistloc = twist(tsrloct) - aoades
c
c           write(*,*)'tsrloc'
c           
           twistsp(i) = max(min(twmax,twistloc),twmin)
c
c          cldes
c
           cldes  = x*optcl(indpro-1)+(1.-x)*optcl(indpro)
c
c	   write(*,*)'cls ',optcl(indpro-1),cldes,optcl(indpro)
c
c	   chord 03 12 2025 improve chord in inner part
c
c          (1) from Betz no restrictions
c
           chloc   = chDes(rloc,cldes) 
c
c          guess avr cL-des for estimation of location of max chord
c
c          Oct 2026: chroot and cldesavr are now in module mem (were
c          uninitialised locals). rchmax = radius where the Betz chord
c          of chBe reaches chmax, i.e. the inverse of
c          c(r) = c0/sqrt(4/9+(tsr r/R)^2), c0 = 16 pi R/(9 B cL tsr)
c          (the old expression 9 B cL tsr chmax/(16 pi) was inverted)
c
           cldess  = cldesavr
           rchmax  = 0.
           if (cldess .gt. 0.) then
              chb0 = 16.*pi*rtip/(9.*B*cldess*tsr)
              arg  = (chb0/chmax)**2 - 4./9.
              if (arg .gt. 0.) rchmax = rtip/tsr*sqrt(arg)
           end if
           if (i .eq. 1) write(*,'(a,f8.3,a,f8.3)')
     +        ' Design: cL-des avr = ',cldess,'  r(chmax) = ',rchmax
           dch     = chmax  - chroot
           drr     = rchmax - rroot
c
c          (2) transition from root to max chord
           if (drr .gt. 0.) then
              stch    = dch/drr
              chtrans = chroot + stch*(rloc-rroot)
              if(rloc.gt.rroot.and.rloc.lt.rchmax)chloc=chtrans
           end if
c
c          (3) root section
           if(rloc.lt.rroot)chloc=chroot
c
           chsp(i)=min(chmax,chloc)
c
	   rout = rsecsp(i)
           rr   = rout/rtip
c
	   write(*,'(6f12.6)')
     +     rout,twistsp(i),chsp(i),thicksp(rr),cldes,aoades
	   write(iout,'(6f12.6)')
     +     rout,twistsp(i),chsp(i),thicksp(rr),cldes,aoades
c
c          find name of profile of next smallest thicknet
c
           thickdessec = thicksp(rr)
           minthick    = prothick(nopr)
           if(thickdessec.lt.minthick)thickdessec=minthick
c
           prdname = ""
	   do k =1,nopr
              if(thickdessec.ge.prothick(k))then
                 prdname =namepr(k)
                 goto 888
              end if
           end do
c
888	   write(ioutd,'(3f12.3,a12)')
     +     rout,twistsp(i),chsp(i),prdname
	end do
        close(unit=iout)
        close(unit=ioutd)
c
c     Oct 2026: design mode has no deflection data -> planar blade
c
        do i = 1,nsec
           oopdefsp(i) = 0.
           oopdefS(i)  = 0.
        end do
c
c     do i =1,nsec
c
c
c--------------------------------------------------------------------------------
C     prepare SPLINE INTERPOLATION of blade data 
c
c     chord
c
      AB1=(chsp(2)-chsp(1  ))/(rsecsp(2)-rsecsp(1))
      AB2=(chsp(Nsec)-chsp(Nsec-1))/(rsecsp(Nsec)-rsecsp(Nsec-1))
      CALL SPLINE(rsecsp,chsp,Nsec,AB1,AB2,chS)
      write(*,*)'spline for chord done'
c
c     twist
c
      AB1=(twistsp(2)-twistsp(1  ))/(rsecsp(2)-rsecsp(1))
      AB2=(twistsp(Nsec)-twistsp(Nsec-1))/(rsecsp(Nsec)-rsecsp(Nsec-1))
      CALL SPLINE(rsecsp,twistsp,Nsec,AB1,AB2,twistS)
c
      write(*,*)'spline for twist done'
      write(*,*)'END design'
c
	return
	end
c
c-------------------------------------------------------------------
c      airfoil analysis
c-------------------------------------------------------------------
c
c---------------------------------------------
c---------------------------------------------
c   xa = rtip - tiplen
c   ya = chord(xa)
c   yas= slope at xa
c   x (input) : location of chord
c   y (output): chord (x)
c   (1) elliptic shape = infinite slope at rtip
c
c---------------------------------------------
	subroutine TipShapeEl(xa,ya,yas,x,y)
c---------------------------------------------
	use mem
c
	real aa,bb,xm
c
        bb = sqrt(ya**2 +(yas*ya)**2)
        xm = (bb*xa+rtip*ya*yas)/(ya*yas+bb)
        aa = rtip-xm
c
        y = bb*sqrt(1.-((x-xm)/aa)**2)
c
	return
	end	
c---------------------------------------------------    
c   (2) parabolic shape from chord and smooth slope at xa = rtip - tiplen
c       chord at rtip = 0.  
c----------------------------------------------------
        subroutine TipShapePara(xa,ya,yas,x,y)
c----------------------------------------------------
	use mem
c
	real aa,bb,cc
c
	aa = ya-yas*(xa-rtip)
	aa = aa/((xa**2-rtip**2)-2.*xa*(xa-rtip))
c
	bb = yas - 2.*aa*xa
	cc = ya  - aa*xa**2-bb*xa
c
        y = aa*x*x+bb*x+cc
c
	return
	end
c
c-------------------------------------------------------------------
c      airfoil analysis
c-------------------------------------------------------------------
c
c-------------------------------------------------------------------
	subroutine Airfoils
c-------------------------------------------------------------------
c
	use mem
c
	real rthpr(20)
	character*20 nout2
	character*200 pline
	real va, vl, vd
	integer ios, ic, nlift
c
	write(*,*)'Routine AIRFOILS ******************'
c
	minthick = 1.1
c
c------------------------------------------------------------------
c     read names and thick thickness of aerodynamic profiles
c------------------------------------------------------------------
c
      IOIN = 10
      nin  = "./ProThick.in"
      OPEN(UNIT=IOIN, FILE=NIN, FORM='FORMATTED',STATUS='OLD')
C
      write(*,*)'Profile name and thickness'
      write(*,781)'name','thickness','rel loc','abs loc'
781   format(4a15)  
C 
c     read one line of header !!
c
      READ(IOIN,*)
c--------------------------------------------------------------------------------------
c     read in nd lines from ProThick.in
c
      IOut = 13
      nout = "th.out"
      OPEN(UNIT=IOut,FILE=Nout,FORM='FORMATTED',STATUS='unknown')
c
      Nd = 1 
 50   READ(IOIN,*,END=51,ERR=51)namepr(nd),prothick(nd)
c      write(*,*)'nd ',nd, namepr(nd),prothick(nd)
c
c     set minthick
c
      if (prothick(nd).lt.minthick)minthick=prothick(nd)
c
c     find location of profile from thickness distribution
c
      dr = 0.001
      nn = int(1./dr)
      do i=0,nn
        rth = dr*i
        thcomp=thicksp(rth)
        if(prothick(nd).gt.thcomp)goto 777
      end do
c
777   rthpr(nd) = rth
      Write(*   ,'(a15,3f15.3)') namepr(nd),prothick(nd),rth,rth*rtip
      Write(iout,'(a15,3f15.3)') namepr(nd),prothick(nd),rth,rth*rtip
c
      Nd = Nd+1
      goto 50
C
 51   nd   = nd-1
      nopr = nd
      write(*,*)nopr,' lines of profile description read'
      Write(*,*)
      close(unit=iout)
c
c------------------------------------------------------------------------------
c     analysis and interpolaton of aerodynamic data 
c------------------------------------------------------------------------------
c
c     Oct 2026: cldesavr (module mem) = mean design cL of the
c     lifting profiles only (cylinders with cL = 0 excluded)
      cldesavr = 0.
      nlift    = 0
c
c     Oct 2026: unit number was never assigned
      IOut2 = 14
      Nout2 = 'ProProp.out'
      OPEN(UNIT=IOut2,FILE=Nout2,FORM='FORMATTED',STATUS='unknown')
c
      write(*,*)'profile parameters:'
      write(*    ,'(a8,9a12)')
     +     'profile','location','L2D-max','aoa-des','cL-des',
     +     'AOA-max','cL-max','aoaLzero','slopeL0','No Po'
      write(iout2,'(a8,9a12)')
     +     'profile','location','L2D-max','aoa-des','cL-des',
     +     'AOA-max','cL-max','aoaLzero','slopeL0','No Po' 
c
c     nopr = number of profiles
      do i =1,nopr
         IOIN   = 10
         NIN   = namepr(i) // ".aer"
         OPEN(UNIT=IOIN,FILE=NIN,FORM='FORMATTED',STATUS='OLD')
c
c        Oct 2026: line-by-line reading. A data line starts with three
c        numbers (aoa [deg], cL, cD); further columns (cm, ...) are
c        ignored. Header/comment/blank lines are skipped, tabs and
c        Windows line ends (CR) are accepted. Max. 300 points.
c
         Np(i) = 0 
 30      READ(IOIN,'(a)',END=31) pline
         do ic = 1, len(pline)
            if (ichar(pline(ic:ic)).eq.9.or.ichar(pline(ic:ic)).eq.13)
     +         pline(ic:ic) = ' '
         end do
         read(pline,*,iostat=ios) va, vl, vd
         if (ios .ne. 0) goto 30
         if (Np(i) .ge. 300) then
            write(*,*)'WARNING ',trim(nin),': > 300 points, rest',
     +                ' ignored'
            goto 31
         end if
         Np(i) = Np(i)+1
         aoain(i,np(i)) = va
         clin(i,np(i))  = vl
         cdin(i,np(i))  = vd
         if (np(i) .gt. 1) then
            if (aoain(i,np(i)) .le. aoain(i,np(i)-1)) write(*,*)
     +         'WARNING ',trim(nin),': aoa not increasing, point',np(i)
         end if
         goto 30
c
31       close(ioin)
         if (np(i) .lt. 4) then
            write(*,*)'ERROR ',trim(nin),': less than 4 polar points'
            stop
         end if
c
c	 write(*,*)'airfoil: ',namepr(i),np(i),' lines'
c        np(i) number of lines in profile "i" 
c
c---------------------------------------------------------------
c        search for aoa at which cL/cD = max 
c--------------------------------------------------------------
c
	 gzmax = -1000
	 do j = 1,np(i)
	    gz = clin(i,j)/cdin(i,j)
	    if (gz.gt.gzmax)then
               gzmax = gz
               indopt = j
            end if
	 end do
c
	optcl(i) =  clin(i,indopt)
        optaoa(i)= aoain(i,indopt)
c
	if(abs(optcl(i)).lt.1.e-3)optaoa(i)=0.
c
c---------------------------------------------------------------
c        search for aoa at which cL = max 
c--------------------------------------------------------------
c
        clmax = -1.
	 do j = 1,np(i)
	    if (clin(i,j).gt.clmax)then
               clmax = clin(i,j)
               indmax = j
            end if
	 end do
c
	maxcl(i) =  clin(i,indmax)
        maxaoa(i)= aoain(i,indmax)
c
c---------------------------------------------------------------
c        search for aoa at which cL = 0. 
c--------------------------------------------------------------
c
        indzero = 0
	 do j = 1,np(i)
            if(aoain(i,j).gt.-20.and.aoain(i,j).lt.20.)then
	       if (clin(i,j).lt.0.)then
                  indzero = j
               end if
             endif
	 end do
c
	if(indzero.lt.1)indzero = 1
        zeroaoa(i)= aoain(i,indzero)
        zeroslope(i) =
     +  (clin(i,indzero+1)-clin(i,indzero))/
     +  (aoain(i,indzero+1)-aoain(i,indzero))
c
c---------------------------------------------------------------    
c       output
c-----------------------------------------------------------------------
c
        ilast = i
c
        optprrad = rtip*rthpr(i)
        write(*    ,123)nin,optprrad,gzmax,optaoa(i),optcl(i),
     +  maxaoa(i),maxcl(i),zeroaoa(i),zeroslope(i),np(i)
        write(iout2,123)nin,optprrad,gzmax,optaoa(i),optcl(i),
     +  maxaoa(i),maxcl(i),zeroaoa(i),zeroslope(i),np(i)
c 
        if (optcl(i) .gt. 1.e-3) then
           cldesavr = cldesavr + optcl(i)
           nlift    = nlift + 1
        end if
c        write(*,*)'cldesavr ',cldesavr
c
C        SPLINE INTERPOLATION 
C
c	 write(*,*) 'prepare SPLINE data for Polars '
c
c     cl 
c
         AB1 =  (clin(i,2)-clin(i,1  ))/(aoain(i,2)-aoain(i,1))
         AB2 =  (clin(i,Np(i))-clin(i,np(i)-1))/
     +          (aoain(i,Np(i))-aoain(i,Np(i)-1))
	 do j=1,np(i)
            aoasp(j)=aoain(i,j)
            clsp(j) =clin(i,j)
         enddo
c
         CALL SPLINE(aoasp,clsp,Np(i),AB1,AB2,clSs)
	 do j=1,np(i)
            cls(i,j) = clss(j)
         enddo
C
c     cd
c
         AB1 =  (Cdin(i,2)-CDin(i,1  ))/(aoain(i,2)-aoain(i,1))
         AB2 =  (Cdin(i,Np(i)) -Cdin(i,Np(i)-1))/
     +          (aoain(i,Np(i))-aoain(i,Np(i)-1))
	 do j=1,np(i)
            aoasp(j)=aoain(i,j)
            cdsp(j) =cdin(i,j)
         enddo
         CALL SPLINE(aoasp,Cdsp,Np(i),AB1,AB2,CdSs)
	 do j=1,np(i)
            cds(i,j) = cdss(j)
         enddo
c
      enddo
c     do i=1,nopr
c
c     18 11 2025 write last profile to ProProp.out
c
      optprrad = rtip
      write(iout2,123)nin,optprrad,gzmax,optaoa(ilast),optcl(ilast),
     +   maxaoa(ilast),maxcl(ilast),zeroaoa(ilast),zeroslope(ilast),
     +   np(ilast)
c
123   format(a8,8f12.4,i12)
c
      if (nlift .gt. 0) cldesavr = cldesavr/float(nlift)
      write(*,'(a15,F6.2)')'cldesavr = ',cldesavr
c
      write(*,*)'minthick = ',minthick
c
      write(*,*)'PROFILE Analysis done'
c
      return
      end
c
c--------------------------------------------------
	subroutine Bezier(bb,xt,npb)
c--------------------------------------------------
c
c Oct 2026: 1-D Bezier (Bernstein) smoothing
c   bb(1..npb) : values at equally spaced design stations (input)
c   xt(1..npb) : smoothed values at the same stations (output)
c   evaluated with de Casteljau's algorithm at t = (i-1)/(npb-1).
c   Because rsecsp is equally spaced in design mode, this is exactly
c   the 2-D Bezier curve through the points (rsecsp(j), bb(j)) taken
c   at the stations. The old version read bb as (2,0:npb) pairs and
c   used 2(npb+1) values, i.e. data beyond nsec.
c--------------------------------------------------
c
	integer npb, i, j, lev
	real bb(npb), xt(npb), w(300), t
c
        if (npb .lt. 3 .or. npb .gt. 300) then
           do i = 1, npb
              xt(i) = bb(i)
           end do
           write(*,*)'Bezier: no smoothing for npb = ',npb
           return
        end if
c
	do i = 1, npb
           t = float(i-1)/float(npb-1)
           do j = 1, npb
              w(j) = bb(j)
           end do
           do lev = 1, npb-1
              do j = 1, npb-lev
                 w(j) = (1.-t)*w(j) + t*w(j+1)
              end do
           end do
           xt(i) = w(1)
        end do
c
	return
        end
c
c--------------------------------------------------
c
      subroutine smoothCHORD
c	
      use mem
c
      real ab1,ab2
c
      write(*,*)'routine SMOOTH CHORD *********'
c
c     smooth chord
c
      call Bezier(chsp,chspsm,nsec)
c
      do i =1,nsec
         chsp(i)=chspsm(i)
      end do
c
C     prepare SPLINE INTERPOLATION of smoothed chord
c
      AB1=(chsp(2)   -chsp(1     ))/(rsecsp(2)   -rsecsp(1))
      AB2=(chsp(Nsec)-chsp(Nsec-1))/(rsecsp(Nsec)-rsecsp(Nsec-1))
      CALL SPLINE(rsecsp,chsp,Nsec,AB1,AB2,chS)
c
      return
      end
c
c-----------------------------------------------------
c-----------------------------------------------------
c     
c     FUNCTIONS
c
c-----------------------------------------------------
c     Prandtl's F
c     from (for example) Hansen (3rd Ed) p 44  
c-----------------------------------------------------
c
c--------------------------
      function FPR(x,phi)    
c--------------------------
c
      use mem
c
c     Eq. (6.34) and WWL76 3rd Eq on page 35
      f   = 0.5*B*(1.-x)/(x*sin(phi))
c     Eq. (6.33)
      FPR = 2./pi*acos(exp(-f))
c
      return
      end
c
c-----------------------------------------------------
c     Burton's F
c     from Ramdin (MSc Thesis, 2017) p 28  
c-----------------------------------------------------
c
c--------------------------------
      function FBu(x,tsrl,a)    
c--------------------------------
c
      use mem
c
      sq = sqrt(1.+(tsrl*x/(1.-a))**2)
      f   = 0.5*B*(1.-x)*sq/x
c     
      FBu = 2./pi*acos(exp(-f))
c
      return
      end
c
c-----------------------------------------------------
c     Burton's  root loss
c     page 84 Eq (3.80) 
c     
c-----------------------------------------------------
      function RL(x,phi)
c
      use mem
c
      xr  = rroot/rtip
      if (x.gt.xr)then
         f   = 0.5*B*(x-xr)/(x*sin(phi))
         RL  = 2./pi*acos(exp(-f))
      else
         RL = 1.e-4
      endif
c
      return
      end
c
c-----------------------------------------------------
c     thickness distribution of blade
c-----------------------------------------------------
c
c---------------------------------
      function thickPoly(rred)    
c---------------------------------
c
      real k(0:3)
c
c     initial cubic regression polynom for thickness from 4 points:
c     r = 1    th =  .17
c     r = 2/3  th =  .21
c     r = 1/3  th =  .4 (thickest meaningful profile)
c     r = 0    th = 1.  (cylinder)
c
c     0 \le rred \le 1 as well as thick 
c
      k(0) =  1. 
      k(1) = -2.6782
      k(2) =  3.023 
      k(3) = -1.1748
c
      thick = 0.
      do i=0,3
        thick = thick + k(i)*rred**i
      end do
c     Oct 2026: the function result was never assigned
      thickPoly = thick
c
      return
      end
c
c---------------------------------
      function thicksp(rred)    
c---------------------------------
c
      use mem
c
c	write(*,*)'AB1 und 2 ',AB1,AB2
c	write(*,*)'r 12 th 12 ',rth(1),rth(2),th(1),th(2)
c
      call SPLINT(dthr,dthth,dthSp,irth,rred,thint,dummy)
      thicksp = thint
      return
      end
c
c-----------------------------------------------------
c     twist from Betz
c-----------------------------------------------------
c
      function twist(tsrloct)    
c
	use mem
c
      twist = atan(2./(3.*tsrloct))      
      twist = 180.*twist/pi
c
      return
      end
c
c-------------------------------------------------------------
c     chord from Betz or Schmitz and geometric tip reduction
c--------------------------------------------------------------
c
      function chDes(rloc,cldes)    
c
      use mem
c
      real chloc1, xa, ya, yas, c0, s
      real chtip, chBe
c
c     Oct 2026: the tip curve is anchored at xa = rtip - tiplen with
c     the Betz chord and its analytic slope AT xa (before: chord and a
c     single-precision finite-difference slope, dr = 1e-5, at rloc)
c
      chloc1 = chBe(rloc,cldes)
      xa     = rtip-tiplen
      ya     = chBe(xa,cldes)
      c0     = 16.*pi*rtip/(9.*B*cldes*tsr)
      s      = 4./9. + (tsr*xa/rtip)**2
      yas    = -c0*(tsr/rtip)**2*xa/s**1.5
c
      chDes = chloc1
c
      itip = 0
      if(tipshape.eq.'E')itip = 1
      if(tipshape.eq.'P')itip = 2
c
      if(rloc.gt.xa) then
         SELECT CASE(ITIP)
            CASE(1)
               call TipShapeEl(xa,ya,yas,rloc,chtip)
               chDes = chtip
            CASE(2)
               call TipShapePara(xa,ya,yas,rloc,chtip)
               chDes = chtip
            CASE DEFAULT
               chDEs = chloc1
         end SELECT
      endif
c
      return
      end
c
c------------------------------------------------------------
c    see Gasch, 8. Ed, p 206 Eq. 5.64 (Betz)
c------------------------------------------------------------
      function chBe(rloc,cldes)    
c------------------------------------------------------------
c
      use mem
c
      chBe = 16.*pi*rtip/(9.*B*cldes*tsr)
c      write(*,888)'B cldes tsr', B,cldes,tsr
      chBe = chBe/(sqrt(4./9. +(TSR*rloc/rtip)**2))
c  
c      write(*,888)'om TSR chbe ',om, tsr, chbe
c
888   format(a30,3f8.3)
      return
      end		
c
c-----------------------------------------------------------
c    see Gasch, 8. Ed, p 206 Eq. 5.65 (Schmitz)
c-----------------------------------------------------------
      function chSc(rloc,cldes)    
c-----------------------------------------------------------
c
      use mem
c
      al1  = atan(rtip/(tsr*rloc))
      chSc = 16.*pi*rloc/(B*cldes)
      chSc = chSc*(sin(al1/3.))**2
c
      write(*,*)'rloc, cldes chsc',rloc,cldes,chSc
c
      return
      end		
c
c---------------------------------------
c       numbers grow very fast therefore shift to FLOAT
c--------------------------------------
	real function fnoverk(n,k)
c-------------------------------------
c
	integer n,k,kk
c
c       Oct 2026: in fixed form 'if(..)then k=n-k' was an assignment to
c       a variable THENK; symmetry now on a local copy (k unchanged)
	kk = k
	if(2*kk.gt.n) kk = n-kk
        fnoverk = 1.
c
	do i=1,kk
           t = Float(n+1-i)/Float(i)
           fnoverk = fnoverk*t
	end do
c
c	write(*,*)'n over k',fnoverk
c
	return
	end
c
c----------------------------------------------------------
c       glauert correction from Hansen Eqs (8.18/44/45) 
c       for a > ac
c----------------------------------------------------------
	real function ahansen(Kg,ac)
c----------------------------------------------------------
c
	real kg, ah
c
        ah = kg*(1.-2.*ac)+2.
        ah = ah*ah+4.*(kg*ac*ac-1.)
        if(ah.lt.0.)ah=0.
        ah = sqrt(ah)
        ahansen = 0.5*(2.+kg*(1.-2.*ac)-ah)
c
	return
        end
c
c----------------------------------------------------------
c       glauert correction from Nrel TP 36881 Eq 15 p 7  
c       for a > ac
c----------------------------------------------------------
	real function anrel(ct,F)
c----------------------------------------------------------
c
	real ct, F
c
c        anrel = ct*(50.-36*F)+12.*F*(3.*F-4.)
c        anrel = (18.*F-20.-3.*sqrt(anrel))/(36.*F-50.)
        anrel = 25.*ct-24.*F-18.*cT*F+18.*F*F
        if(anrel.lt.0)anrel=0.
        anrel = -20.+18.*F-3.*sqrt(2.)*sqrt(anrel)
        anrel = anrel/(36.*F-50.)
c
c	write(*,*)'ct F anrel ',ct, f, anrel
c
	return
        end
c
c----------------------------------------------------------
c       twist bend
c----------------------------------------------------------
	subroutine twistbend(vw,rr,adpi)
c----------------------------------------------------------
c       Oct 2026:
c       - search over all nseltw stations (was fixed to 12)
c       - the same radial offset is used for the search and for the
c         interpolation weights (stations rstw measured from the
c         blade root: rq = rr - rtwoff, rtwoff = rroot;
c         set rtwoff = 0 if El-Twist.dat uses absolute radii)
c       - no extrapolation: r and wind speed are clamped to the table
c----------------------------------------------------------
	use mem
c
	real vw, rr, adpi
	real rq, vv, rtwoff, ranf, rend, vanf, vend
	real fq11, fq12, fq21, fq22
	integer i, nranf, nrend, nwanf, nwend
c
	adpi = 0.
	if (nseltw .lt. 2 .or. icutout .lt. 4) return
c
	rtwoff = rroot
	rq = rr - rtwoff
	rq = max(rstw(1), min(rq, rstw(nseltw)))
c
c	interval of the radial stations (rstw increasing)
c
	nranf = 1
	do i = 1, nseltw-1
	   if (rq .ge. rstw(i)) nranf = i
	end do
	nrend = nranf + 1
	ranf  = rstw(nranf)
	rend  = rstw(nrend)
c
c	wind speeds: columns 3 .. icutout (m/s, step 1)
c
	vv    = max(3., min(vw, float(icutout)))
	nwanf = int(vv)
	if (nwanf .ge. icutout) nwanf = icutout - 1
	nwend = nwanf + 1
	vanf  = float(nwanf)
	vend  = float(nwend)
c
c       2D linear interpolation according to wiki
c
	fq11 = eltw(nranf,nwanf)
	fq12 = eltw(nranf,nwend)
	fq21 = eltw(nrend,nwanf)
	fq22 = eltw(nrend,nwend)
c
	adpi =        fq22*(rq  -ranf)*(vv  -vanf)
	adpi = adpi + fq12*(rend-rq  )*(vv  -vanf)
	adpi = adpi + fq21*(rq  -ranf)*(vend-vv)
	adpi = adpi + fq11*(rend-rq  )*(vend-vv)
	adpi = adpi/((rend-ranf)*(vend-vanf))
c
	return
        end
c
c----------------------------------------------------------
c       a opt
c----------------------------------------------------------
	real function aopt(is,x)
c----------------------------------------------------------
c
	use mem
c
	real k(0:4)
c
	k(0) =  0.2502
	k(1) =  0.5297
	k(2) = -1.0601
	k(3) =  0.6539    
	k(4) =  0.026
c
        select case(is)
          case(1)
c
c         Betz: a = 1 / 3
c
             aopt = 1./3.
          case(2)
c
c         Jens (2022)
c
             aopt = 0.
             do i=0,4
                aopt = aopt+k(i)*x**i
             end do   
             if (aopt.lt.0.25)aopt =0.25
             if (aopt.gt.0.40)aopt =0.40
          case(3)
c
c         trial for Gamma = const 
c
c              write(321,*)'v rt pi b tsr ',vwind,rtip,pi,b,tsr
c              normalized Gamma by vin * rtip
c
              gaopt = 8.*pi/(9.*b*tsr)
c              write(321,*)'gaopt = ',gaopt
              tsrl = tsr*x
c
c             this is a very crude approximation
c             valid only if ap << 1
c             a limiter may be appropriate
c
              ap = 2./(9.*tsrl*tsrl)
              if(ap.gt.1.)ap=1.
              cc = tsr*B*gaopt*(1.+ap)/(4.*pi)
c              write(321,*)'tsrl ap cc = ',tsrl,ap,cc
              if(cc.lt..25)then
                 aopt = .5-sqrt(0.25-cc)
              else
c                 write(321,*)'cc failed'
                 aopt = 0.5
              endif
              if (aopt.lt.0.  )aopt =0.0
              if (aopt.gt.0.50)aopt =0.5
c              write(321,*)'aopt = ',aopt
          case default   
             aopt = 1./3.
        end select
	return
        end
c