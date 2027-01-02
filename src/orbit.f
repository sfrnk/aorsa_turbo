* Integration along a field line (see eqdsk_setup.f): derivatives (f) from
* splines of B on the grid, and the integrator (extint)

*     surf2 (in ceez.f) for several functions at the same point: the weights of the
*     spline under tension are the same for all of them. The spline is
*        sum over a, b = 1, 4 of  wx(a) * wy(b) * c(a, b)
*     with the values (1, 2) and second derivatives (3, 4) at i-1 and i, j-1 and j.
*     surf1 stores the derivatives with the dimensions m, n of the grid in use.

      subroutine surf2_weights(xx, yy, m, n, x, y, sigma, i, j, wx, wy)
      implicit none
      integer m, n, i, j, intrvl
      real xx, yy, x(m), y(n), sigma, wx(4), wy(4)
      external intrvl

      j = intrvl(yy, y, n) + 1
      i = intrvl(xx, x, m) + 1
      call tension(xx - x(i-1), x(i) - xx, x(i) - x(i-1),
     &   abs(sigma) * (m - 1) / (x(m) - x(1)), wx)
      call tension(yy - y(j-1), y(j) - yy, y(j) - y(j-1),
     &   abs(sigma) * (n - 1) / (y(n) - y(1)), wy)

      contains

      subroutine tension(del1, del2, dels, s, w)
      real del1, del2, dels, s, w(4), sinhm1, sinhm2, sinhms, dummy, c
      w(1) = del2 / dels
      w(2) = del1 / dels
      if (s .eq. 0.0) then
         c = - del1 * del2 / (6.0 * dels)
         w(3) = c * (del2 + dels)
         w(4) = c * (del1 + dels)
      else
         call snhcsh(sinhm1, dummy, s * del1, -1)
         call snhcsh(sinhm2, dummy, s * del2, -1)
         call snhcsh(sinhms, dummy, s * dels, -1)
         c = 1.0 / (s * s * dels * (1.0 + sinhms))
         w(3) = c * del2 * (sinhm2 - sinhms)
         w(4) = c * del1 * (sinhm1 - sinhms)
      end if
      end subroutine tension
      end

      real function surf2_sum(z, zp, m, n, i, j, wx, wy)
      use size_mod
      implicit none
      integer m, n, i, j
      real z(nmodesmax, mmodesmax), zp(m, n, 3)
      real wx(4), wy(4)
      surf2_sum =
     &     wx(1) * (wy(1) * z(i-1, j-1)     + wy(2) * z(i-1, j)
     &            + wy(3) * zp(i-1, j-1, 1) + wy(4) * zp(i-1, j, 1))
     &   + wx(2) * (wy(1) * z(i, j-1)       + wy(2) * z(i, j)
     &            + wy(3) * zp(i, j-1, 1)   + wy(4) * zp(i, j, 1))
     &   + wx(3) * (wy(1) * zp(i-1, j-1, 2) + wy(2) * zp(i-1, j, 2)
     &            + wy(3) * zp(i-1, j-1, 3) + wy(4) * zp(i-1, j, 3))
     &   + wx(4) * (wy(1) * zp(i, j-1, 2)   + wy(2) * zp(i, j, 2)
     &            + wy(3) * zp(i, j-1, 3)   + wy(4) * zp(i, j, 3))
      end

c
c***************************************************************************
c
      subroutine f(x, y, dy)
      use size_mod        

      implicit none

      integer fcount, nnodex, nnodey, nxmx, nymx 

      real x, phi, y(3), dy(3), br, bz, bphi, modb, x_extint, sgn_vprl
      real bratio_phi
      real xprime, yprime, dxdphi, dydphi, dr, dz, rt, capr, xwleft
      
*-------------------------------------------------------------
*     450 x 450 modes:
*     IMPORTANT!! The following dimensions must exactly match 
*     those in subroutine the main program in eqdsk_setup.f
*-------------------------------------------------------------
c     integer, parameter:: nmodesmax = 450, mmodesmax = 450
      
      
      real bxn(nmodesmax, mmodesmax), byn(nmodesmax, mmodesmax), 
     &   bzn(nmodesmax, mmodesmax), bmod(nmodesmax, mmodesmax),
     &   bratio(nmodesmax, mmodesmax)

      real sigma, surf2_sum, wx(4), wy(4)
      integer i, j
      real zbxn (nmodesmax, mmodesmax, 3)
      real zbyn (nmodesmax, mmodesmax, 3)
      real zbzn (nmodesmax, mmodesmax, 3)
      real zbmod(nmodesmax, mmodesmax, 3)
      real zbratio(nmodesmax, mmodesmax, 3)
      real xprimea(nmodesmax), yprimea(mmodesmax)

      common/fcom/ bxn, byn, bzn, bmod, bratio, 
     &   dr, dz, rt, xwleft, sgn_vprl, modb, bratio_phi, 
     &   dxdphi, dydphi, capr, nxmx, nymx,fcount, nnodex, nnodey

      common/spline_com/sigma, zbxn, zbyn, zbzn, zbmod, zbratio, 
     &   xprimea, yprimea

      phi = x
      xprime = y(1)
      yprime = y(2)


      call surf2_weights(xprime, yprime, nnodex, nnodey, xprimea,
     &   yprimea, sigma, i, j, wx, wy)
      br = surf2_sum(bxn, zbxn, nnodex, nnodey,
     &   i, j, wx, wy)
      bz = surf2_sum(byn, zbyn, nnodex, nnodey,
     &   i, j, wx, wy)
      bphi = surf2_sum(bzn, zbzn, nnodex, nnodey,
     &   i, j, wx, wy)
      modb = surf2_sum(bmod, zbmod, nnodex, nnodey,
     &   i, j, wx, wy)
      bratio_phi = surf2_sum(bratio, zbratio, nnodex, nnodey,
     &   i, j, wx, wy)
      x_extint = xprime + xwleft   != xprime + rwleft -rt
      capr = x_extint + rt         != xprime + rwleft


      if (bphi/modb <= 1.0e-2) then !find dX/dell if b_{\phi} < 1\% |B|
         dxdphi = sgn_vprl * br / modb
         dydphi = sgn_vprl * bz / modb
      else 
         dxdphi = sgn_vprl * capr * br / bphi
         dydphi = sgn_vprl * capr * bz / bphi
      end if


      dy(1) = dxdphi
      dy(2) = dydphi

      fcount = fcount + 1

      return
      end

c
c***************************************************************************
c


      subroutine fdtau(dtau, nxdim, nydim, len_x, modb_x,
     .               n_theta_max, n_psi_max, norb_dim, sinth2_init, 
     .               modb_init, n_theta_,
     .               i_psi, i, j, nphi_enter, nphi_exit, sgn_vprl)

      implicit none

      integer n_theta_max, n_psi_max, norb_dim, n_theta, i_psi
      integer nxdim, nydim

      real dtau(n_theta_max)
      real len_x(norb_dim), modb_x(norb_dim)

      real sinth2_init(n_theta_max, n_psi_max)

      integer n_theta_(n_psi_max), i, j, nphi_enter, nphi_exit

      real mri, b_ip1, b_i, dl, l_ip1, l_i, sgn_vprl, argi, modb_init
      real costh_i, tanth2_i, sinth2_i, costh2_i

*     -------------------------------------------------
*     This subroutine calculates the time (dtau)
*     that a particle stays in the (i, j) spatial cell
*     -------------------------------------------------

      l_i =   len_x(nphi_enter)
      l_ip1 = len_x(nphi_exit)

      b_i =   modb_x(nphi_enter)
      b_ip1 = modb_x(nphi_exit)

      mri = b_ip1 / b_i
      dl = l_ip1 - l_i
      dl = dl * sgn_vprl

      do n_theta = 1, n_theta_(i_psi)

         dtau(n_theta) = 0.0

         sinth2_i = b_i / modb_init * sinth2_init(n_theta, i_psi)
         costh2_i = 1.0 - sinth2_i
         tanth2_i = sinth2_i / costh2_i
         costh_i = sqrt(costh2_i)
         
         if(sinth2_i .gt. 1.0) cycle

         argi = 1.0 - (mri - 1.0) * tanth2_i


*        -------
*        Passing
*        -------
         if(argi .ge. 0.0) then          ! passing

            dtau(n_theta) = dl / sgn_vprl
     .            * 2.0 / abs(costh_i) / (1.0 + sqrt(argi))
         end if

*        -------
*        Trapped
*        -------
         if(argi .lt. 0.0) then          ! trapped

            dtau(n_theta) = dl / sgn_vprl
     &           * 2.0 * abs(costh_i)  / (mri - 1.0) / sinth2_i
         end if

      end do
      

      return
      end


c
c***************************************************************************
c
!check limits here JCW
      SUBROUTINE EXTINT (NMAX, X, Y, F, H0, MMAX, ERROR)
      INTEGER NMAX, MMAX
      REAL   X, H0, Y(NMAX)
C
C          A DEFERRED-LIMIT INTEGRATOR (J.P. BORIS AND N.K. WINSOR)
C
C         THIS SUBROUTINE INTEGRATES UP TO 100 SIMULTANEOUS FIRST ORDER
C     ORDINARY DIFFERENTIAL EQUATIONS FROM X TO X + H0 BY REPEATED EX-
C     TRAPOLATIONS ON A MIDPOINT RULE. UP TO 10 EXTRAPOLATIONS MAY BE
C     REQUESTED BEFORE REDUCTION OF THE INITIAL STEPSIZE IS CARRIED OUT.
C     (REF. R. BULIRSCH AND J. STOER -  NUMERISCHE MATHEMATIK 8,1 (1966)
C
C     NMAX         THE TOTAL NUMBER OF DEPENDENT VARIABLES BEING INTE-
C                  GRATED. THERE WILL BE ONE FIRST ORDER EQUATION FOR
C                  EACH DEPENDENT VARIABLE.
C
C     X            THE INDEPENDENT VARIABLE, X IS TREATED AS REAL AND
C                  MONOTONIC DURING THE INTEGRATION STEP. THE VALUE OF
C                  X ON RETURN FROM ''EXT INT'' CONTAINS THE VALUE WHICH
C                  IS APPROPRIATE TO THE LENGTH OF THE INTEGRATION ACTU-
C                  ALLY PERFORMED. IF CONVERGENCE HAS BEEN OBSERVED IN
C                  MMAX OF FEWER EXTRAPOLATIONS, X (AT EXIT) = X (AT
C                  ENTRY) + H0. ON ENTRY X MUST BE SET TO THE INITIAL
C                  VALUE OF THE INDEPENDENT VARIABLE FOR THE INTEGRATION
C                  STEP BEING CONTEMPLATED.
C
C     Y            THE DEPENDENT VARIABLES. EACH DEPENDENT VARIABLE Y(N)
C                  (FOR N = 1, 2, .., NMAX) IS INTEGRATED FROM X TO X+H0
C                  IF ADEQUATE CONVERGENCE, AS DEFINED BY THE ''ERROR''
C                  SUBROUTINE, OCCURS IN MMAX OR FEWER EXTRAPOLATIONS.
C
C     F            THE DERIVATIVE SUBROUTINE SUPPLIED BY THE USER FOR
C                  HIS PARTICULAR PROBLEM. IT MUST BE OF THE FORM
C                  F (X, Y, DY) WHERE THE ARRAY DY(N) (FOR N = 1,2, ...,
C                  NMAX) IS RETURNED CONTAINING THE NMAX DERIVATIVES
C                  (DY(N)/DX)(X,Y).
C
C     H0           IS THE BASIC STEPSIZE OF THE INTEGRATION. IF CONVER-
C                  GENCE OCCURS WITHIN MMAX EXTRAPOLATIONS, X RETURNS
C                  FROM EXT INT WITH THE VALUE X + H0. THE VALUES IN THE
C                  ARRAY Y ARE THE VALUES OF THE DEPENDENT VARIABLES AT
C                  THIS VALUE OF X. IF CONVERGENCE DOES NOT OCCUR, H0 IS
C                  HALVED AND THE ENTIRE EXTRAPOLATION PROCEDURE IS
C                  REPEATED AND REPEATED AGAIN UNTIL CONVERGENCE OCCURS.
C                  AN ATTEMPT HAS BEEN MADE TO UTILIZE AS MUCH PREVIOUS-
C                  LY COMPUTED INFORMATION AS POSSIBLE WHEN H0 MUST BE
C                  HALVED FOR CONVERGENCE.
C
C     MMAX        CONTAINS THE NUMBER OF TIMES EXTRAPOLATION IS ATTEM-
C                  PTED BEFORE H0 IS HALVED. THIS VALUE WILL VARY WITH
C                  COMPUTER ROUND-OFF ERROR AND WITH THE TYPE AND NUMBER
C                  OF EQUATIONS BEING INTEGRATED. IN ALL CASES, HOWEVER,
C                  ONE SHOULD SPECIFY AN MMAX 'GQ' 2. THE STEPSIZE FOR
C                  FUTURE ITERATIONS IS SELECTED AND RETURNED IN H0.
C                  THIS NEW VALUE IS CHOSEN SO THAT CONVERGENCE WILL BE
C                  OBSERVED AT ABOUT THE 0.66*MMAX-TH EXTRAPOLATION.
C                  AS WRITTEN, MMAX.LE.10.
C
C     ERROR        IS A SUBROUTINE WHICH IS USED TO DETERMINE THE SATIS-
C                  FACTORY CONVERGENCE OF EACH INDIVIDUAL EQUATION BEING
C                  INTEGRATED. AN EXAMPLE IS GIVEN WHICH CORRESPONDS TO
C                  THE ERROR CRITERION USED BY BULIRSCH AND STOER.
C                      THE CALLING SEQUENCE IS
C                  ERROR (M, DY, CONV, FINISH) WHERE M IS THE ORDER OF
C                  EXTRAPOLATION, DY IS THE VECTOR OF INCREMENTS TO THE
C                  DEPENDENT VARIABLES Y, CONV IS A VECTOR OF LOGICALS
C                  WHICH ARE .TRUE. COMPONENTWISE WHEN THE CORRESPONDING
C                  DEPENDENT VARIABLE HAS CONVERGED, AND FINISH IS
C                  RETURNED .TRUE. WHEN THE ENTIRE SYSTEM OF EQUATIONS
C                  HAS SATISFIED THE CONVERGENCE CRITERION.
C
      LOGICAL LATERL, CONV(100), PREVIN, FINISH
      REAL   STEPFC, X0, U, SUM, YM, BETA, H, DEN, SQRT2, YP
      INTEGER J, K, L, M, N, LMAX, KASIDE, PTS, MM, MMAXP
      INTEGER KMIN
      REAL   HM(11), S(11), P(11), YBAR(100,11), Y0(100)
      REAL   YNEW(100), YOLD(100), DY(100), DY0(100), YHOLD(7,10,100)


! INITIALIZE..100
      MMAXP = MMAX + 1
      SQRT2 =  SQRT(2.0)
      FINISH = .FALSE.
      LATERL = .FALSE.
      X0 = X
      DO N = 1,NMAX
        Y0(N) = Y(N)
      END DO
      LMAX = (MMAX + 1)/2 + 1
      CALL F (X0, Y, DY0)

! START A NEW LEVEL..200

  204 X = X0 + H0
      KMIN = 1
      STEPFC = 2.0**(MMAX/3.0+0.5)
      DO N = 1, NMAX
         CONV(N) = .FALSE.
      END DO

      IF (.NOT.LATERL .OR. (MMAX.LT.1)) GO TO 203
C     ELSE BEGIN SHIFTING OLD INFORMATION INTO POSITION..
      DO N = 1, NMAX
        Y(N) = YHOLD(2,1,N)
        YBAR(N,1) = Y(N)
        DO L = 1, LMAX
          MM2 = MMAX - 2
          MMIN = IABS(2*L-3)
          DO M = MMIN, MM2
             YHOLD(L,M,N) = YHOLD (L+1, M+2, N)
          END DO
        END DO
      END DO
C
C COMPUTING BETA AND ASSOCIATED QUANTITIES..300
  203 H = H0/2
      HM(1) = H0/2.0
      HM(2) = H0/4.0
      HM(3) = H0/6.0
      BETA = 0.25/(H0*H0)
C
C EXTRAPOLATIONS OF HIGHER ORDER EXPANSIONS..400
      DO 400 MM = 1, MMAXP

C     BEGINNING THE LOOP OVER MMAX EXTRAPOLATIONS IN THIS LEVEL..
        M = MM - 1
        STEPFC = STEPFC/SQRT2
        PREVIN = .FALSE.
        IF (LATERL.AND.(M.LT.MMAX - 1)) PREVIN = .TRUE.
        KASIDE = 2
        IF (2*(M/2).EQ.M) KASIDE = 3
        L = (M + 1)/2 + 1
        IF (M.GT.2) HM(MM) = HM(MM-2)/2
        H = HM(MM)
        S(MM) = 1 -  EXP(-BETA*H*H)

        IF (PREVIN) GO TO 503
C       ELSE GENERATE THE M-TH MIDPOINT INTEGRAL..
          DO N = 1, NMAX
            YOLD(N) = Y0(N)
            YNEW(N) = Y0(N) + H*DY0(N)
          END DO
          CALL F (X0+H, YNEW, DY)
          PTS = (H0*1.000001)/H
          DO 405 K = 2, PTS
C         BEGIN THE MIDPOINT INTEGRATION..
            DO N = 1, NMAX
              U = YOLD(N) + 2*H*DY(N)
              YOLD(N) = YNEW (N)
              YNEW (N) = U
            END DO
            CALL F (X0 + K*H, YNEW, DY)
            IF ((K.NE.KASIDE).OR.(L.LT.2)) GO TO 405
C           ELSE BEGIN PUTTING INFORMATION ASIDE..
              DO N = 1, NMAX
                YHOLD (L, M, N) = (YNEW(N) + YOLD(N) + H*DY(N))/2.0
              END DO
              L = L - 1
              KASIDE = 2*KASIDE
C           END OF PUTTING INFORMATION ASIDE
  405     CONTINUE
C         END OF THE MIDPOINT INTEGRATION

C
C NOW ADVANCE THE DEPENDENT VARIABLES..500
  503   IF (M.GT.0) GO TO 504
        DO N = 1, NMAX
          YBAR(N,1) = (YNEW(N) + YOLD(N) + H*DY(N))/2
          Y(N) = YBAR(N,1)
        END DO
        IF (MMAX.EQ.0) GO TO 700
        GO TO 400

C       NOW DETERMINE THE INTERPOLATIONAL POLYNOMIALS..
  504   IF (STEPFC.LT.1.1) KMIN = KMIN + 1
        DEN = 1
        DO K = KMIN, M
          P(K) = ((H/HM(K))**2)
          DO J = KMIN, M
            IF (J.NE.K) P(K) = P(K)*(S(J) - S(MM))/(S(J) - S(K))
          END DO
          DEN = DEN - P(K)
        END DO

C       END DETERMINATION OF THE INTERPOLATIONAL POLYNOMIALS
        DO 500 N=1, NMAX
          IF (CONV(N)) GO TO 500
          YP = Y(N)
          YM = YHOLD (1,M,N)
          IF (.NOT.PREVIN) YM = (YNEW(N) + YOLD(N) + H*DY(N))/2.0
          SUM = 0.0
          IF (M.LT.2) GO TO 501
          DO J = KMIN, M
            SUM = SUM + (YBAR(N,J) - YP)*P(J)
          END DO
  501     DY(N) = 0.0
          IF (DEN.NE.0.0) DY(N) = ((YM - YP) - SUM)/DEN
          Y(N) = YP + DY(N)
          YBAR(N,MM) = YM
  500   CONTINUE

        CALL ERROR (M, DY, CONV, FINISH)
        IF (FINISH) GO TO 700
  400 CONTINUE
C
C PREPARE FOR THE NEXT LEVEL IF NECESSARY..600
      LATERL = .TRUE.
      H0 = H0/2
      GO TO 204

C RETURN..700
  700 H0 = H0 * STEPFC
      RETURN
      END

c
c***************************************************************************
c

      SUBROUTINE ERROR (M, DY, CONV, FINISH)
C
C         THIS VERSION OF THE ERROR ROUTINE CORRESPONDS CLOSELY TO THE
C     VERSION EMPLOYED BY BULIRSCHE AND STOER. THE DIFFERENCES, HOWEVER,
C     ARE NOTEWORTHY. THIS VERSION IS CALLED ONLY AFTER ALL UNCONVERGED
C     DEPENDENT VARIABLES HAVE BEEN EXTRAPOLATED AT ORDER M. THUS AN
C     EXCESSIVE NUMBER OF SUBROUTINE REFERENCES ARE MADE UNNECESSARY.
C         NEW VALUES FOR ANY PARTICULAR DEPENDENT VARIABLE ARE NOT CAL-
C     CULATED AFTER CONVERGENCE, AS DEFINED BY THIS SUBROUTINE, HAS BEEN
C     OBSERVED FOR THAT VARIABLE. THUS POSSIBLE INSTABILITIES ASSOCIATED
C     WITH ATTEMPTS AT OVERCONVERGENCE CAN BE ELIMINATED. ONE OF THESE
C     INSTABILITIES, ARISING FROM RESETTING THE MAGNITUDE VECTOR S AT
C     EVERY EXTRAPOLATION AS DOES THE B - S PROGRAM, IS ELIMINATED BY
C     RESETTING S ONLY AFTER THE CORRESPONDING DEPENDENT VARIABLE HAS
C     CONVERGED ACCORDING TO THE CRITERIA CHOSEN.

      INTEGER M
      REAL   DY(100)
      LOGICAL CONV(100), FINISH
      COMMON /ERRCOM/ EPS, S(100), Y(100), NMAX
      REAL   EPS, S, Y
      INTEGER NMAX, NTIMES (100)
      INTEGER NCONV, N
C     the convergence counts must be kept between calls
      SAVE NTIMES, NCONV


      IF (M==1) THEN
         NTIMES(1:NMAX) = 0
         NCONV = 0
      END IF
      
!      write(*,*) 'orbit err',nmax,m,dy,conv,s(1:nmax),eps

      DO N = 1, NMAX
        IF (.NOT.( ABS(DY(N))/S(N).LT.EPS).OR. CONV(N))  CYCLE
        NTIMES(N) = NTIMES(N) + 1
        IF (NTIMES(N).EQ. 1) NCONV = NCONV + 1
        IF (NTIMES(N).EQ. 2) CONV(N) = .TRUE.
        IF ( ABS(Y(N)).GT. S(N)) S(N) =  ABS(Y(N))
      END DO

      IF (NCONV.EQ.NMAX) FINISH = .TRUE.
      RETURN
      END

c
c***************************************************************************
c
