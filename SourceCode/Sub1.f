c
c-----------------------------------------------------------------------------------------
c      Mai, June 2019 First coding at ETS, Montreal, 
c      2021 - 2022   added more details 
c      2023  July: try propeller mode
c      June 2026  Bhima: Integrated radial aero, added rational ur/gamma_t, and split BEM loop.
c      June 2026  Bhima: Added Calc_Induction_Convergence and BEMoutput subroutines.
c      June 24    APS    gam, etc
c      June 2026  Bhima: Unified Physics into Solver & Elliptic Integrals.
c                        Fixed 'kappa' pass-back bug for structural bending.
c                        Added RadialModel toggle (Hansen vs. Vortex Cylinder).
c      Sept 2026  Bhima: Implemented full Superposition Loop for u_r.
c                        Renamed local ct to c_tang to fix global cT overwrite.
c                        Added 3x outer span sweeps for abem consistency.
c                        Fixed Hansen spanwise geometric projection (sin(kappa)).
c      Oct 2026  corrections (see CHANGES.md):
c                - kappa from the analytic spline slope dz/dr
c                - cylinder start z_j = deflection at R_cyl (zbnd)
c                - sign of the axial shift of the vortex cylinders
c                - fallback iterations keep the Hansen correction
c                - one sweep if RadialModel /= 2, sweep diagnostics
c                - root scan (ctsec) made consistent with the solver
c----------------------------------------------------------------------
       subroutine BEM(cP,cT,errb)
c-----------------------------------------------------------------------
      use mem
      real clint(2),cdint(2),dct(0:1)
      real zero(100),aoabs(100)
      real slope, theta, dFx, dFz, kappa
      real ur, clintth, cdintth
      real cthr, dFzinc, stgp, ctinc, cdl, dz
      real oopdefi, dzdr, dum, rb, dabmax
      real term1, term2, term3, x, z
      real thick1, thick2, kg
      real gamma_t, gam, phi, w2, cn, c_tang, TL
      real aset, da, a_prev, a1, a2
      real a, dd, BB, cp_loc, ctloc, ctaer
      integer ibs, j, nprs, na, izero, isweep, nsweep
      real funcBS, rtbis
      character*2 iters
      character*5 pstring
      character*20 nout2, nout3, nout4, nout5
      logical bsearch
      bsearch   = .FALSE.

      errb = 0.	
      ac = 0.4
      om    = rpm*pi/30.
      vtip  = om*rtip
      TSR   = vtip/vwind
      write(*,*)'BEM: vwind TSR=',vwind, tsr
      write(*,*)

      IOOUT  = 11
      nout  = './Bem.out'
      OPEN(UNIT=ioout,FILE=Nout,Form='formatted',status='unknown')
      
      IO2  = 2
      nout2  = './wt-perf.out'
      OPEN(UNIT=io2,FILE=Nout2,Form='formatted',status='unknown')
      IO3  = 3
      nout3  = './FAST.out'
      OPEN(UNIT=io3,FILE=Nout3,Form='formatted',status='unknown')
      io4  = 4        
      nout4 = 'BS.out'
      OPEN(UNIT=io4,FILE=nout4,Form='formatted',status='unknown')
      io5  = 17 
      nout5 = 'bisecAOA.out'
      OPEN(UNIT=io5,FILE=nout5,Form='formatted',status='unknown')

      write(*,101)'r ',' a ','ap ','F','w','chord','twist','phi ',
     +            'aoa','cL','cD','L2D','cNo','cTa','dFn','dFt','Ga',
     +            'iter','err','th','Prof','It','dFx','dFz','kappa',
     +            'cTloc',' a_r ',' u_r '
      write(ioout,101)'r ',' a ','ap ','F','w','chord',
     +            'twist','phi ',
     +            'aoa','cL','cD','L2D','cNo','cTa','dFn','dFt','Ga',
     +            'iter','err','th','Prof','It','dFx','dFz','kappa',
     +            'cTloc',' a_r ',' u_r '

      dr = (rtip-rroot)/float(nsec)
c
      if (DesMode)then
         nspl = Nsec
      else
         nspl = ndes
      end if
c
c     out-of-plane deflection at the annulus boundaries j = 0..nsec
c     (start position z_j of the vortex cylinders, RadialModel = 2)
c
      do j = 0, nsec
         rb = rroot + float(j)*dr
         call SPLINT(rsecsp,oopdefsp,oopdefS,Nspl,rb,zbnd(j),dum)
      end do
      
c     Initialize abem arrays for the first superposition sweep
      do i=1,300
         abem(i)  = 0.3
         apbem(i) = 0.0
      end do
c
c     sections are only coupled through the vortex cylinders:
c     without them (RadialModel /= 2) one sweep gives the same result
c - Changed on - 11.10.2026
      nsweep = 1
      if (RadialModel .eq. 2) nsweep = 10

c     OUTER SPAN ITERATIONS for Superposition Consistency
      do isweep = 1, nsweep
         dabmax = 0.
         thick1 = 1.
         thick2 = 0.	
         thrust = 0.
         torque = 0.
         aold   = .3
         anew   = .3
         apold  = 0.
         apnew  = eps

c        BEGIN section loop
         do i=1,nsec 
            iter = 1
            bsearch = .false.
            if (isweep .eq. 1) bsearch = .true.
            
            do kk = 1,100
               zero(kk) = 0.
               aoabs(kk) = 0.
            end do
            r = rroot + 0.5*dr + (i-1)*dr

            if (DesMode)then
               nspl = Nsec
            else
               nspl = ndes
            end if

            call SPLINT(rsecsp,chsp   ,chS,   Nspl,r,chord,dummy)
            call SPLINT(rsecsp,twistsp,twistS,Nspl,r,twist,dummy)
c           deflection z(r) and its exact spline slope dz/dr
            call SPLINT(rsecsp,oopdefsp,oopdefS,Nspl,r,oopdefi,dzdr)
            rbem(i) = r

            if (twistb)then
               call twistbend(vwind,r,eltwist)
               twist = twist - eltwist
            endif

            if(chord.lt.0)chord = 0.001
            rred = r/rtip
            th   = thicksp(rred)

            thick2 = th
            if(thick2.gt.thick1)then
                th = thick1
            else
                thick1 = thick2
            endif
            if(th.lt.minthick) th = minthick

            call Get_Aero_Coeffs(th, xp, clintth, cdintth)
            tsrloc = om*r/vwind

           if (bsearch)then
              dct(0) = 0.
              dct(1) = 0.
              dd     = 1.
              izero = 0
              nprs = indpro
              na = 100
              da = 1.0/float(na)
              do ibs=1,na
                 do j = 0,1
                    a    = (ibs+j-1)*da
                    dct(j) = funcBS(a,r,chord,twist)
                 end do
                 a1 = (ibs-1)*da
                 a2 =     ibs*da
                 dd = dct(0)*dct(1)
                 if(dd.lt.0.)then
                  izero = izero + 1
                  zero(izero) = rtbis(r,chord,twist,a1,a2,1.e-8)
                  call ctsec(zero(izero),r,chord,twist,ctloc,ctaer,
     +                aoabs(izero))
                 end if
               end do
               write(io4,211)r,izero,(zero(j),j=1,8)
               write(io5,211)r,izero,(aoabs(j),j=1,8)
211            format(f10.2,i6,8f8.3)
           end if

           If (izero.gt.1) then
              da = 0.25*abs(zero(2)-zero(1))
              aset = zero(1)
           else
              da = 0.05
              aset = zero(1)
           endif

 10         iter  = iter + 1

            if(iter.gt.1)then
               aold  = anew
               apold = apnew
            end if   

c           solver: 1 = fixed point (default)
c                   2 = under-relaxed fixed point, last 10 iterations
c                   3 = bisection around aset (disabled since 2023;
c                       enable with: if(izero.ne.1) iiters = 3)
            iiters = 1
            iters  = ' F'
            if(iter.gt.maxiter-10)then
               iiters=2
               iters = ' R'
            endif

            if (i .eq. 1) then
               a_prev = 0.0
            else
               a_prev = abem(i-1)
            endif

c          --------------------------------------------------------------------
c          Unified Physics and Numerical Convergence Solver
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
            call Calc_Induction_Convergence(iiters, i, r, chord, twist,
     +              dr, aold, apold, a_prev, th, xp, oopdefi, 
     +              dzdr, aset, da, anew, apnew, erri, phi, w2, 
     +              cn, c_tang, cthr, ur, gam, gamma_t, TL, clintth, 
     +              cdintth, kappa)
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
           if(erri.gt.eps.and.iter.lt.maxiter) goto 10

           if(erri.gt.errb)errb=erri

           dT  =  0.5*dens*B*chord*w2*cn*dr
           dFt =  0.5*dens*B*chord*w2*c_tang*dr
           dTa = dT/ (B*dr)
           dFta= dFt/(B*dr)
           dQ  =  dFt*r
           dT  = dT/1000.
           dFt = dFt/1000.
           dQ  = dQ/1000.
           clo = clintth
           cdo = cdintth

           dabmax  = max(dabmax, abs(anew-abem(i)))
           abem(i) = anew
           apbem(i)= apnew

           dFx = dTa * cos(kappa)
           dFz = dTa * sin(kappa)

           if (isweep .eq. nsweep) then
              call BEMoutput(r, anew, apnew, TL, w2, chord, twist, phi, 
     +                    clo, cdo, cn, c_tang, dTa, dFta, gam, iter, 
     +                    erri, th, iters, dFx, dFz, kappa, cthr, ur)

              write(io2,105)chord,th*chord,twist
              pstring = 'PRINT'
              drnodes = dr
              write(io3,106)r,twist,drnodes,chord,indpro,Pstring
           end if

            thrust = thrust + dT
            torque = torque + dQ
         end do
         if (nsweep .gt. 1) write(*,'(a,i2,a,e10.3)')
     +      ' sweep ',isweep,': max change of a = ',dabmax
      end do

      pow = om*torque
      write(*,*)
      write(*,103)'Thrust= ',thrust,' kN'
      write(*,103)'Torque= ',torque,' kNm'
      write(*,103)'Power = ',pow   ,' kW'
      write(ioout,103)'Thrust= ',thrust,' kN'
      write(ioout,103)'Torque= ',torque,' kNm'
      write(ioout,103)'Power = ',pow   ,' kW'

      Pref = 0.5*dens*ar*vwind**3
      Tref = 0.5*dens*ar*vwind**2
      cp   = 1000.*pow/Pref
      cT   = 1000.*thrust/Tref
      
      write(*,103)'v-wind = ',vwind
      write(*,103)'TSR = ',TSR
      write(*,103)'pitch = ',glopitch
      write(*,103)'cP = ',cp
      write(*,103)'cT = ',cT
      write(*,103)'cP/cT = ',cp/cT
      write(*,103)'cQ = ',cp/tsr
      write(*,103)'errb  = ',errb
      
      write(ioout,103)'cP = ',cp
      write(ioout,103)'cT = ',cT
      write(ioout,103)'cQ = ',cp/tsr
      write(ioout,103)'TSR = ',TSR
      write(ioout,103)'pitch = ',glopitch
      write(ioout,103)'errb  = ',errb

      Close(UNIT=ioout)
      Close(UNIT=io2)
      Close(UNIT=io3)
      Close(UNIT=io4)
      Close(UNIT=io5)

101   format(14a8,             4a9,       a8,    a9,    a5,  a3, 6a9)
102   format(a10,f8.3,a12)
103   format(a20,f12.4,a10)
104   format(2(a15,f12.4))
105   format(3f12.6)
106   format(4f12.6,i5,a10)
500   format(3a12)   
504   format(2f12.6)
888   format(a10,2f12.6)
      end

c------------------------------------------------------------------------
c       rtbis from NUMERICAL RECIPES pp 347 (bisection)
c       Oct 2026: funcBS no longer needs nprs, xp (taken from mem)
c------------------------------------------------------------------------
      function rtbis(r,chord,twist,x1,x2,xacc)
      use mem
      integer jmax, j
      real rtbis, x1, x2, xacc, funcBS
      real r, chord, twist
      real dx, f0, fmid, xmid
      external funcBS
      parameter (jmax=40)
      fmid = funcBS(x2,r,chord,twist)
        f0   = funcBS(x1,r,chord,twist)
      if (f0*fmid.gt.0.) write(*,*)'rtbis: root not bracketed, r=',r
      if (f0.lt.0.) then
         rtbis = x1
         dx    = x2 - x1
      else
         rtbis = x2
         dx    = x1 - x2
      end if
      do j = 1,jmax
         dx   = 0.5*dx
           xmid = rtbis + dx
         fmid = funcBS(xmid,r,chord,twist)
         if(fmid.le.0.)rtbis = xmid
         if(abs(dx).lt.xacc.or.fmid.eq.0.)return
      enddo
      write(*,*)'too many bisections'
        end
c
c------------------------------------------------------------------------
c       residual of the momentum/blade-element balance for a given a
c------------------------------------------------------------------------
      function funcBS(a,r,chord,twist)
      use mem
      real funcBS, a, r, chord, twist, ctloc, ctaer, aoas
        call ctsec(a,r,chord,twist,ctloc,ctaer,aoas)
      funcBS = ctloc - ctaer
        return
      end
c
c------------------------------------------------------------------------
c       ctsec: local thrust coefficient of an annulus for a given a
c
c       ctloc: momentum theory, same model as the fixed-point solver
c              4 F a (1-a)                 for a <= acrit
c              4 F (acrit**2+(1-2acrit)a)  for a >  acrit (Hansen)
c       ctaer: blade element, sigma * cn * W**2 / V**2
c              (equals sigma*cn*(1-a)**2/sin(phi)**2, but stays finite
c               for a = 1)
c       a' from a'(1+a') tsr_loc**2 = a(1-a)  (ideal rotor estimate)
c
c       Classical BEM only (no deflection kappa, no radial induction):
c       the scan is a diagnostic of multiple solutions (BS.out).
c       Oct 2026: x, ac were undefined; cn was compared with cT
c       without sigma*W**2/V**2; a' used tsr_loc instead of tsr_loc**2;
c       both thickness-interpolation polars were the same profile.
c------------------------------------------------------------------------
        subroutine ctsec(a,r,chord,twist,ctloc,ctaer,aoas)
      use mem
        real a, r, chord, twist, ctloc, ctaer, aoas
        real tsl, ap, phi, w2, x, fp, sig, clv, cdv, cn
        real FPR, RL
c
        tsl  = om*r/vwind
        ap   = 0.5*(sqrt(1. + 4.*a*(1.-a)/(tsl*tsl)) - 1.)
        phi  = atan2(vwind*(1.-a), (r*om*(1.+ap)))
        if (phi .lt. 1.e-4) phi = 1.e-4
        w2   = (vwind*(1.-a))**2 + (r*om*(1.+ap))**2
        aoas = 180.*phi/pi - twist
c
        call AeroAt(aoas, clv, cdv)
        cn   = clv*cos(phi) + cdv*sin(phi)
c
        x    = r/rtip
        fp   = FPR(x,phi)*RL(x,phi)
        sig  = B*chord/(2.*pi*r)
c
        ctaer = sig*cn*w2/(vwind*vwind)
        if (a .gt. acrit) then
           ctloc = 4.*fp*(acrit*acrit + (1.-2.*acrit)*a)
        else
           ctloc = 4.*fp*a*(1.-a)
        endif
      return
      end
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine Calc_Induction_Convergence(iiters, isec, r, chord, 
     +           twist, dr, aold, apold, a_prev, th, xp, oopdefi, 
     +           dzdr, aset, da, anew, apnew, erri, phi, w2, 
     +           cn, c_tang, cthr, ur, gam, gamma_t, TL, clintth, 
     +           cdintth, kappa)
c---------------------------------------------------------------------------
c     Oct 2026:
c     - dzdr  : exact slope of the deflection spline (was oopdefim1)
c     - z_j   : deflection at the cylinder radius R_cyl (zbnd, set in
c               BEM); was the spline 2nd-derivative array oopdefS(j)
c     - axial shift: uz_cyl = uz_cyl + duz_shift (sign checked against
c               direct integration of vortex rings)
c     - iiters = 2 keeps the Hansen correction, under-relaxed
c     - a' clamp (>= -0.5) restored, erri protected against anew = 0
c---------------------------------------------------------------------------
      use mem
      integer iiters, isec
      real r, chord, twist, dr, aold, apold, a_prev, th, xp
      real oopdefi, dzdr, aset, da
      real anew, apnew, erri, phi, w2, cn, c_tang, cthr
      real ur, gam, gamma_t, TL, clintth, cdintth, kappa
      
      real phid, cdl
      real R_cyl, k2, k, term1, term2, term3
      real a_in, a_out, da_j, gamma_tj
      real AA, kG, sigH, ahansen, a_guess, a1, a2, denom
      real z_j, dz_ij, v_norm, v_tang
      real uz_cyl, uz_total, duz_shift, step_z, Z_ring
      real k2_ring, k_ring, term_front, term_K, term_E, duz_ring
      real FPR, RL, rtbis, relax
      integer n_steps, n, j
      parameter (relax = 0.5)
      
      real Elliptic_K, Elliptic_E
      external Elliptic_K, Elliptic_E

      a_guess = aold

c     --- Part 1: Kinematics & Blade Deflection ---
c     local cone angle from the analytic slope of the deflection spline
c     (planar blade: dzdr = 0 -> kappa = 0, conic: constant kappa)
      if (r .le. rroot) then
         kappa = 0.0
      else
         kappa = atan(dzdr)
      endif 

c     ==================================================================
c     RADIAL PHYSICS TOGGLE (1 = Hansen, 2 = Vortex Cylinder)
c     ==================================================================
      if (RadialModel .eq. 2) then
         ur = 0.0
         uz_cyl = 0.0
         ! Superposition Loop over all annulus boundaries j = 0 to nsec
         do j = 0, nsec
            R_cyl = rroot + float(j) * dr
            
            ! axial start position of cylinder j = blade deflection at
            ! its radius R_cyl (computed once per BEM call in zbnd)
            z_j   = zbnd(j)
            dz_ij = oopdefi - z_j 

            ! Induction inside boundary R_cyl
            if (j .eq. 0) then
               a_in = 0.0
            else if (j .eq. isec) then
               a_in = a_guess
            else
               a_in = abem(j)
            endif
            
            ! Induction outside boundary R_cyl
            if (j .eq. nsec) then
               a_out = 0.0
            else if (j+1 .eq. isec) then
               a_out = a_guess
            else
               a_out = abem(j+1)
            endif
            
            da_j = a_out - a_in
            gamma_tj = 2.0 * vwind * da_j
            
            if (abs(R_cyl - r) .gt. 1.e-5 .and. R_cyl .gt. 0.0) then
               ! 1. Calculate Radial Velocity (u_r) with dz_ij offset
               k2 = (4.0 * r * R_cyl) / ((r + R_cyl)**2 + dz_ij**2)
               if (k2 .ge. 1.0) k2 = 0.999999 
               k = sqrt(k2)
               
               term1 = -(gamma_tj) / (2.0 * pi) * sqrt(R_cyl / r)
               term2 = ((2.0 - k2) / k) * Elliptic_K(k2)
               term3 = (2.0 / k) * Elliptic_E(k2)
               ur = ur + term1 * (term2 - term3)
               
               ! 2. Axial velocity of the cylinder part between its
               !    start z_j and the plane of the point (rings)
               duz_shift = 0.0
               if (abs(dz_ij) .gt. 0.01) then
                  n_steps = 10
                  step_z = dz_ij / float(n_steps)
                  do n = 1, n_steps
                     Z_ring = (float(n) - 0.5) * step_z
                     
                     k2_ring = (4.0 * r * R_cyl) / 
     +                         ((r + R_cyl)**2 + Z_ring**2)
                     if (k2_ring .ge. 1.0) k2_ring = 0.999999
                     k_ring = sqrt(k2_ring)
                     
                     term_front = 1.0/sqrt((R_cyl + r)**2 + Z_ring**2)
                     term_K = Elliptic_K(k2_ring)
                     term_E = Elliptic_E(k2_ring) * 
     +                        (R_cyl**2 - r**2 - Z_ring**2) / 
     +                        ((R_cyl - r)**2 + Z_ring**2 + 1.e-8)
                     
                     duz_ring = (gamma_tj / (2.0 * pi)) * term_front * 
     +                          (term_K + term_E) * step_z
                     duz_shift = duz_shift + duz_ring
                  enddo
               endif
c              point downstream of the cylinder start (dz_ij > 0) sees
c              the extra rings -> more axial induction (sign corrected)
               uz_cyl = uz_cyl + duz_shift
            endif
         enddo
         gamma_t = 2.0 * vwind * (a_guess - a_prev)
         
         ! Total Axial Induction = Baseline BEM + 3D VC Shift
         uz_total = -a_guess * vwind + uz_cyl
         
      else
c        --- Classical Hansen Model ---
         gamma_t = 0.0
         ur = 0.0
         uz_total = -a_guess * vwind
      endif

c     --- PROFESSOR'S FIX 1: First-Order Flow Projection ---
      ! Project BOTH induced velocities (axial and radial) onto local normal
      v_norm = (vwind + uz_total) * cos(kappa) - ur * sin(kappa)
      v_tang = r * om * (1. + apold)

      ! Calculate the flow angle phi using the corrected normal velocity
      phi = atan2(v_norm, v_tang)
      if (phi .lt. 0.) phi = 0.0001
      
      ! Total relative velocity
      w2 = v_norm**2 + v_tang**2
      
      phid = 180.*phi/pi
      aoab = phid - twist

      call Get_Aero_Coeffs(th, xp, clintth, cdintth)
      cn   = clintth*cos(phi) + cdintth*sin(phi)         
      c_tang = clintth*sin(phi) - cdintth*cos(phi)
      cthr = cn*cos(phi) - c_tang*sin(phi)
      if (cthr.gt.2.0) cthr = 2.0

c     --- Part 2: Circulation ---
      cdl = sqrt(clintth**2 + cdintth**2)
      gam = 0.5 * cdl * sqrt(w2) * chord

c     NUMERICAL ROOT FINDING
      TL = FPR(r/rtip, phi) * RL(r/rtip, phi)
      AA = B * chord * cn / (8. * pi * TL * r * (sin(phi))**2)

      if (iiters .eq. 3) then
c        (3) bisection around aset (classical BEM residual, ctsec)
         a1    = max(0., aset - da)
         a2    = min(aset + da, 1.)
         anew  = rtbis(r, chord, twist, a1, a2, 1.e-6)
      else
c        (1) fixed point with Glauert/Hansen correction for a > acrit
         anew  = AA / (1. + AA)
         if (anew.gt.acrit) then
            sigH = chord * B / (2. * pi * r)
            kG   = 4. * TL * sin(phi)*sin(phi) / (sigH * cn)
            anew = ahansen(kG, acrit)
         end if
         if (anew.ge.0.99) anew = 0.99
c        (2) last 10 iterations: same physics, under-relaxed
         if (iiters .eq. 2) anew = aold + relax*(anew - aold)
      endif

      erri  = abs(anew - aold) / max(abs(anew), 1.e-6)
      denom = 8. * TL * pi * r * sin(phi) * cos(phi)
      apnew = (B * chord * c_tang) / denom
      apnew = apnew / (1. - apnew)
      if (apnew .lt. -0.5) apnew = -0.5

      return
      end

c=======================================================================
      subroutine BEMoutput(r, anew, apnew, TL, w2, chord, twist, phi, 
     +           clo, cdo, cn, c_tang, dTa, dFta, gam, iter, 
     +           erri, th, iters, dFx, dFz, kappa, cthr, ur)
c=======================================================================
      use mem

      real r, anew, apnew, TL, w2, chord, twist, phi, clo, cdo, cn
      real c_tang, dTa, dFta, gam, erri, th, dFx, dFz, kappa, cthr, ur
      integer iter
      character*2 iters
      real r2d, a_r

      r2d = 180.0 / pi
c     --- Task 4: Calculate radial induction factor ---
      a_r = ur / vwind

      write(*,100)r,anew,apnew,TL,sqrt(w2),chord,twist,
     +            phi*57.3,aoab,clo,cdo,clo/cdo,cn,c_tang,dTa,dFta,gam,
     +            iter,erri,th,nameprout,iters,dFx,dFz,r2d*kappa,
     +            cthr,a_r,ur
      write(ioout,100)r,anew,apnew,TL,sqrt(w2),chord,twist,
     +            phi*57.3,aoab,clo,cdo,clo/cdo,cn,c_tang,dTa,dFta,gam,
     +            iter,erri,th,nameprout,iters,dFx,dFz,r2d*kappa,
     +            cthr,a_r,ur
  100 format(7f8.3,2f8.1,5f8.3,3f9.1,i8,x,e8.1,x,f8.6,x,a4,x,a2,
     +       5f9.3, e12.4)

      return
      end

c=======================================================================
c     Task 1: Subroutine Get_Aero_Coeffs
c     Oct 2026: aerodynamic look-up moved to AeroAt (also used by the
c     root scan); weight xp stored in mem (xpro) and limited to [0,1];
c     safe fall-back if no profile is thinner than th
c=======================================================================
      subroutine Get_Aero_Coeffs(th, xp, clintth, cdintth)
      use mem
      real th, xp, clintth, cdintth
      real dth
      integer k

      do k =1,nopr
         if (th.lt.prothick(k))then 
             continue
         else
             indpro = k
             goto 123
         endif
      end do     
c     th thinner than every profile (should not happen: th >= minthick)
      k      = nopr
      indpro = nopr

  123 if(k.eq.1) indpro=2      
      nameprout = namepr(k)

c     xp = weight of the thicker profile (indpro-1)
      dth =  prothick(indpro)-prothick(indpro-1)
      xp  = (prothick(indpro)-th)/dth
      if (xp .lt. 0.) xp = 0.
      if (xp .gt. 1.) xp = 1.
      xpro = xp

      call AeroAt(aoab, clintth, cdintth)
      return
      end

c=======================================================================
c     AeroAt: cL, cD at angle of attack aoa (deg), interpolated between
c     profiles indpro (thinner) and indpro-1 (thicker) with weight xpro
c=======================================================================
      subroutine AeroAt(aoa, clv, cdv)
      use mem
      real aoa, clv, cdv
      real clint(2), cdint(2), ys
      integer k, kk, nn, j

      do k = 0,1
         kk = indpro-k
         nn = np(kk)
         do j=1,nn
            aoasp(j) = aoain(kk,j)
            clsp (j) = clin (kk,j)
            clss (j) = cls  (kk,j)
            cdsp (j) = cdin (kk,j)
            cdss (j) = cds  (kk,j)
         enddo	 
         call SPLINT(aoasp,clsp,clss,nn,aoa,clint(k+1),ys)
         call SPLINT(aoasp,cdsp,cdss,nn,aoa,cdint(k+1),ys)
      enddo

      clv = xpro*clint(2)+(1.-xpro)*clint(1)
      if (clv.gt. 3.)clv= 3.
      if (clv.lt.-2.)clv=-2.
      cdv = xpro*cdint(2)+(1.-xpro)*cdint(1)
      return
      end