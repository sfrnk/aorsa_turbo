c
c******************************************************************************
c

      subroutine b2slci (x,y,nb,ize,b,ncalc)
c
c this routine calculates bessel functions i and j of
c complex argument and integer order.
c
c
c      explanation of variables in the calling sequence
c
c x     real part of the complex argument
c       for which i*s or j*s are to be calculated.  if i*s
c       are to be calculated, abs(x) must not exceed exparg
c       (which see below).
c y     imaginary part of the argument.  if j*s are to be
c       calculated, abs(y) must not exceed exparg.
c nb    integer type.  1 + highest order to be calculated.
c       it must be positive.
c ize   integer type.  zero if j*s are to be calculated, 1
c       if i*s are to be calculated.
c b     real array dimensioned b(2,nb), need not be initialized by user.
c       if the routine terminates normally, (ncalc=nb), it returns
c       j(or i)-sub-zero through j(or i)-sub-nb-minus-one of z in b.
c       the real parts of the results are returned in b(1,n) and the
c       corresponding imaginary parts are returned in b(2,n) for n=1,2,
c       ...,nb.  (in the documentation below, br(n) and bi(n) refer to
c       b(1,n) and b(2,n), respectively.)
c ncalc integer type, need not be initialized by user.
c       before using the results, the user should check that
c       ncalc=nb, i.e. all orders have been calculated to
c       the desired accuracy.  see error returns below.
c
c
c       explanation of machine-dependent constants
c
c nsig  decimal significance desired.  should be set to
c       ifix(alog10(2)*nbit+1), where nbit is the number of
c       bits in the mantissa of a real variable.
c       setting nsig higher will increase cpu time without
c       increasing accuracy, while setting nsig lower will
c       decrease accuracy.  if only single-precision
c       accuracy is desired, replace nbit by the number of
c       bits in the mantissa of a single-precision variable.
c       the relative truncation error is limited to t=.5*10
c       **-nsig for order greater than abs(z), and for order
c       less than abs(z) (general test), the relative error
c       is limited to t for function values of magnitude at
c       least 1, and the absolute error is limited to t for
c       smaller values.
c nten  largest integer k such that 10**k is machine-
c       representable in real.
c largez upper limit on the magnitude of z.  bear in mind
c       that if abs(z)=n, then at least n iterations of the
c       backward recursion will be executed.
c exparg largest real argument that the library
c       exp routine can handle.
c
c
c                            error returns
c
c       let g denote either i or j.
c       in case of an error, ncalc.ne.nb, and not all g*s
c  are calculated to the desired accuracy.
c       if ncalc.lt.0, an argument is out of range.  nb.le.0
c  or ize is neither 0 nor 1 or ize=0 and abs(y).gt.exparg,
c  or ize=1 and abs(x).gt.exparg.  in this case, the vectors
c  br and bi are not calculated, and ncalc is set to
c  min0(nb,0)-1 so ncalc.ne.nb.
c       nb.gt.ncalc.gt.0 will occur if nb.gt.magz and abs(g-
c  sub-nb-of-z/g-sub-magx+np-of-z).lt.10.**(nten/2), i.e. nb
c  is much greater than magz.  in this case, br(n) and bi(n)
c  are calculated to the desired accuracy for n.le.ncalc,
c  but for ncalc.lt.n.le.nb, precision is lost.  if n.gt.
c  ncalc and abs(g(ncalc-1)/g(n-1)).eq.10**-k, then the last
c  k significant figures of g(n-1) (=br(n)+i*bi(n)) are
c  erroneous.  if the user wishes to calculate g(n-1) to
c  higher accuracy, he should use an asymptotic formula for
c  large order.
c
      real            x          ,y          ,b          ,pr         ,
     1                pi         ,plastr     ,plasti     ,poldr      ,
     2                poldi      ,psaver     ,psavei     ,exparg     ,
     3                test       ,tover      ,tempar     ,tempai     ,
     4                tempbr     ,tempbi     ,tempcr     ,tempci     ,
     5                sign       ,sumr       ,sumi       ,zinvr      ,
     6                zinvi
      dimension       b(2,nb)
c
c machine dependent data for 7600 and cray
c
c      data nsig,nten,largez,exparg
c     1    /15,293,100000,741.66e0/
c     data nsig/15/,nten/293/,largez/100000/,exparg/741.66/

C MACHINE DEPENDENT DATA FOR VAX
C
c     DATA NSIG,NTEN,LARGEZ,EXPARG
c    1    /7,38,10000.,88.02/

c
c machine dependent data for IBM 580 workstation
c
c     data nsig/15/,nten/308/,largez/100000/,exparg/709.78/
      data nsig/15/,nten/308/,largez/100000/,exparg/709.78/

      tempar = sqrt(x*x+y*y)
      magz = ifix((tempar))
      if (nb.gt.0 .and. magz.le.largez .and.
     1    ((ize.eq.0 .and. abs(y).le.exparg) .or.
     2                               (ize.eq.1 .and. abs(x).le.exparg)))
     3    go to 101
c
c error return -- z, nb, or ize is out of range
c
      ncalc = min0(nb,0)-1
      return
  101 sign = (float(1-2*ize))
      ncalc = nb
c
c use 2-term ascending series for small z
c
      if (tempar**4 .lt. .1e0**nsig) go to 136
c
c initialize the calculation of the p*s
c
      nbmz = nb-magz
      n = magz+1
      if (abs(x) .lt. abs(y)) go to 102
      zinvr = 1.e0/(x+y*y/x)
      zinvi = -y*zinvr/x
      go to 103
  102 zinvi = -1.e0/(y+x*x/y)
      zinvr = -x*zinvi/y
  103 plastr = 1.e0
      plasti = 0.e0
      pr = sign*(float(2*n))*zinvr
      pi = sign*(float(2*n))*zinvi
      test = 2.e0*1.e1**nsig
      m = 0
      if (nbmz .lt. 3) go to 105
c
c calculate p*s until n=nb-1.  check for possible overflow.
c
c the following devious computation replaces
c     tover=10.0**(nten-nsig)
c and is necessitated by the poor power algorithm on the ncar 7600
c in order to prevent overflow
c
      intemp = nten-nsig
      inhlf = intemp/2
      tover = 10.0**inhlf*10.0**(intemp-inhlf)
      nstart = magz+2
      nend = nb-1
      do 104 n=nstart,nend
         poldr = plastr
         poldi = plasti
         plastr = pr
         plasti = pi
         pr = sign*((float(2*n))*(plastr*zinvr-plasti*zinvi)-poldr)
         pi = sign*((float(2*n))*(plasti*zinvr+plastr*zinvi)-poldi)
         if ((pr/tover)**2+(pi/tover)**2-1.e0) 104,104,106
  104 continue
      n = nend
c
c calculate special significance test for nbmz.gt.2.
c
      tempbi = max(abs(pr),abs(pi))
      tempbi = tempbi*sqrt(2.e0*1.e1**nsig*
     1         sqrt(((pr/tempbi)**2+(pi/tempbi)**2)*
     2                         ((plastr/tempbi)**2+(plasti/tempbi)**2)))
      test = max(test,tempbi)
c
c calculate p*s until significance test is passed.
c
  105 n = n+1
      poldr = plastr
      poldi = plasti
      plastr = pr
      plasti = pi
      pr = sign*((float(2*n))*(plastr*zinvr-plasti*zinvi)-poldr)
      pi = sign*((float(2*n))*(plasti*zinvr+plastr*zinvi)-poldi)
      if ((pr/test)**2+(pi/test)**2 .lt. 1.e0) go to 105
      if (m .eq. 1) go to 110
c
c calculate strict variant of significance test, and
c calculate p*s until this test is passed.
c
      m = 1
      tempbi = max(abs(pr),abs(pi))
      tempbr = sqrt(((pr/tempbi)**2+(pi/tempbi)**2)/
     1                          ((plastr/tempbi)**2+(plasti/tempbi)**2))
      tempbi = (float(n+1))/tempar
      if (tempbr+1.e0/tempbr .gt. 2.e0*tempbi)
     1    tempbr = tempbi+sqrt(tempbi**2-1.e0)
      test = test/sqrt(tempbr-1.e0/tempbr)
      if ((pr/test)**2+(pi/test)**2-1.e0) 105,110,110
  106 nstart = n+1
c
c to avoid overflow, normalize p*s by dividing by tover.
c calculate p*s until unnormalized p would overflow.
c
      pr = pr/tover
      pi = pi/tover
      plastr = plastr/tover
      plasti = plasti/tover
      psaver = pr
      psavei = pi
      tempcr = plastr
      tempci = plasti
      test = 1.e1**(2*nsig)
  107 n = n+1
      poldr = plastr
      poldi = plasti
      plastr = pr
      plasti = pi
      pr = sign*((float(2*n))*(plastr*zinvr-plasti*zinvi)-poldr)
      pi = sign*((float(2*n))*(plasti*zinvr+plastr*zinvi)-poldi)
      if (pr**2+pi**2 .le. test) go to 107
c
c calculate backward test, and find ncalc, the highest n
c such that the test is passed.
c
      tempbr = sqrt((plastr**2+plasti**2)/(poldr**2+poldi**2))
      tempbi = (float(n))/tempar
      if (tempbr+1.e0/tempbr .gt. 2.e0*tempbi)
     1    tempbr = tempbi+sqrt(tempbi**2-1.e0)
      test = .5e0*(1.e0-1.e0/tempbr**2)/1.e1**nsig
      test = ((plastr**2+plasti**2)*test)*((poldr**2+poldi**2)*test)
      pr = plastr*tover
      pi = plasti*tover
      n = n-1
      nend = min0(nb,n)
      do 108 ncalc=nstart,nend
         poldr = tempcr
         poldi = tempci
         tempcr = psaver
         tempci = psavei
         psaver = sign*((float(2*n))*(tempcr*zinvr-tempci*zinvi)-poldr)
         psavei = sign*((float(2*n))*(tempci*zinvr+tempcr*zinvi)-poldi)
         if ((psaver**2+psavei**2)*(tempcr**2+tempci**2)-test)
     1       108,108,109
  108 continue
      ncalc = nend+1
  109 ncalc = ncalc-1
c
c the coefficient of b(n) in the normalization sum is
c m*sqrt(-1)**imag, where m=-2,0, or 2, and imag is 0 or 1.
c calculate recursion rules for m and imag, and initialize
c them.
c
  110 n = n+1
      tempbr = (float(ize))*x+(float(1-ize))*y
      ipos = 0
      if (tempbr) 111,112,111
  111 ipos = ifix((1.1e0*tempbr/abs(tempbr)))
  112 mrecur = 4*((2+ize+ipos)/2)-3-2*(ize+ipos)
      k = 2+ipos+2*ize*ipos**2-ize
      l = n-4*(n/4)
      mlast = 2+8*((k*l)/4)-4*((k*l)/2)
      if (ipos.eq.0 .and. (l.eq.1 .or. l.eq.3)) mlast = 0
      l = l+3-4*((l+3)/4)
      m = 2+8*((k*l)/4)-4*((k*l)/2)
      if (ipos.eq.0 .and. (l.eq.1 .or. l.eq.3)) m = 0
      imrecr = (1-ize)*ipos**2
      imag = imrecr*(l-2*(l/2))
c
c initialize the backward recursion and the normalization
c sum.
c
      tempbr = 0.e0
      tempbi = 0.e0
      if (abs(pi) .gt. abs(pr)) go to 113
      tempar = 1.e0/(pr+pi*(pi/pr))
      tempai = -(pi*tempar)/pr
      go to 114
  113 tempai = -1.e0/(pi+pr*(pr/pi))
      tempar = -(pr*tempai)/pi
  114 if (imag .ne. 0) go to 115
      sumr = (float(m))*tempar
      sumi = (float(m))*tempai
      go to 116
  115 sumr = -(float(m))*tempai
      sumi = (float(m))*tempar
  116 nend = n-nb
      if (nend) 123,120,117
c
c recur backward via difference equation calculating (but
c not storing) br(n) and bi(n) until n=nb.
c
  117 do 119 l=1,nend
         n = n-1
         tempcr = tempbr
         tempci = tempbi
         tempbr = tempar
         tempbi = tempai
         pr = (float(2*n))*zinvr
         pi = (float(2*n))*zinvi
         tempar = pr*tempbr-pi*tempbi-sign*tempcr
         tempai = pr*tempbi+pi*tempbr-sign*tempci
         imag = (1-imag)*imrecr
         k = mlast
         mlast = m
         m = k*mrecur
         if (imag .ne. 0) go to 118
         sumr = sumr+(float(m))*tempar
         sumi = sumi+(float(m))*tempai
         go to 119
  118    sumr = sumr-(float(m))*tempai
         sumi = sumi+(float(m))*tempar
  119 continue
c
c store br(nb), bi(nb)
c
  120 b(1,n) = tempar
      b(2,n) = tempai
      if (n .gt. 1) go to 121
c
c nb=1.  since 2*tempar and 2*tempai were added to sumr and
c sumi respectively, we must subtract tempar and tempai
c
      sumr = sumr-tempar
      sumi = sumi-tempai
      go to 130
c
c calculate and store br(nb-1),bi(nb-1)
c
  121 n = n-1
      pr = (float(2*n))*zinvr
      pi = (float(2*n))*zinvi
      b(1,n) = pr*tempar-pi*tempai-sign*tempbr
      b(2,n) = pr*tempai+pi*tempar-sign*tempbi
      if (n .eq. 1) go to 129
      imag = (1-imag)*imrecr
      k = mlast
      mlast = m
      m = k*mrecur
      if (imag .ne. 0) go to 122
      sumr = sumr+(float(m))*b(1,n)
      sumi = sumi+(float(m))*b(2,n)
      go to 125
  122 sumr = sumr-(float(m))*b(2,n)
      sumi = sumi+(float(m))*b(1,n)
      go to 125
c
c n.lt.nb, so store br(n), bi(n), and set higher orders zero
c
  123 b(1,n) = tempar
      b(2,n) = tempai
      nend = -nend
      do 124 l=1,nend
         b(1,n+l) = 0.e0
         b(2,n+l) = 0.e0
  124 continue
  125 nend = n-2
      if (nend .eq. 0) go to 128
c
c calculate via difference equation and store br(n),bi(n),
c until n=2
c
      do 127 l=1,nend
         n = n-1
         pr = (float(2*n))*zinvr
         pi = (float(2*n))*zinvi
         b(1,n) = pr*b(1,n+1)-pi*b(2,n+1)-sign*b(1,n+2)
         b(2,n) = pr*b(2,n+1)+pi*b(1,n+1)-sign*b(2,n+2)
         imag = (1-imag)*imrecr
         k = mlast
         mlast = m
         m = k*mrecur
         if (imag .ne. 0) go to 126
         sumr = sumr+(float(m))*b(1,n)
         sumi = sumi+(float(m))*b(2,n)
         go to 127
  126    sumr = sumr-(float(m))*b(2,n)
         sumi = sumi+(float(m))*b(1,n)
  127 continue
c
c calculate and store br(1), bi(1)
c
  128 b(1,1) = 2.e0*(b(1,2)*zinvr-b(2,2)*zinvi)-sign*b(1,3)
      b(2,1) = 2.e0*(b(1,2)*zinvi+b(2,2)*zinvr)-sign*b(2,3)
  129 sumr = sumr+b(1,1)
      sumi = sumi+b(2,1)
c
c calculate normalization factor, tempar +i*tempai
c
  130 if (ize .eq. 1) go to 131
      tempcr = (float(ipos))*y
      tempci = (float(-ipos))*x
      go to 132
  131 tempcr = (float(ipos))*x
      tempci = (float(ipos))*y
  132 tempcr = exp(tempcr)
      tempbr = cos(tempci)
      tempbi = sin(tempci)
      if (abs(sumr) .lt. abs(sumi)) go to 133
      tempci = sumi/sumr
      tempcr = (tempcr/sumr)/(1.e0+tempci*tempci)
      tempar = tempcr*(tempbr+tempbi*tempci)
      tempai = tempcr*(tempbi-tempbr*tempci)
      go to 134
  133 tempci = sumr/sumi
      tempcr = (tempcr/sumi)/(1.e0+tempci*tempci)
      tempar = tempcr*(tempbr*tempci+tempbi)
      tempai = tempcr*(tempbi*tempci-tempbr)
c
c normalize
c
  134 do 135 n=1,nb
         tempbr = b(1,n)*tempar-b(2,n)*tempai
         b(2,n) = b(1,n)*tempai+b(2,n)*tempar
         b(1,n) = tempbr
  135 continue
      return
c
c two-term ascending series for small z
c
  136 tempar = 1.e0
      tempai = 0.e0
      tempcr = .25e0*(x*x-y*y)
      tempci = .5e0*x*y
      b(1,1) = 1.e0-sign*tempcr
      b(2,1) = -sign*tempci
      if (nb .eq. 1) go to 138
      do 137 n=2,nb
         tempbr = (tempar*x-tempai*y)/(float(2*n-2))
         tempai = (tempar*y+tempai*x)/(float(2*n-2))
         tempar = tempbr
         tempbr = (float(n))
         b(1,n) = tempar*(1.e0-sign*tempcr/tempbr)+tempai*tempci/tempbr
         b(2,n) = tempai*(1.e0-sign*tempcr/tempbr)-tempar*tempci/tempbr
  137 continue
  138 return
c
c revision history---
c
c october 1978     first added to nssl
c november 1978    changed the value of the machine dependent constant
c                  nten from 322 to 293 to correct an undetected
c                  underflow and subsequent division of 0 by 0 when
c                  besir was called with large n (greater than 140).
c-----------------------------------------------------------------------
      end
c
c uliber     from portlib                                  12/27/80
      subroutine uliber (ierr,messg,nmessg)
c
c dimension of           messg(1+(nmessg-1)/ncpwd), where ncpwd is the
c arguments              number of characters that can be stored in one
c                        integer word.
c
c latest revision        april 1977.
c
c purpose                prints an error message.
c
c usage                  call uliber (ierr,messg,nmessg)
c
c arguments
c
c on input               ierr
c                          error number.  if ierr .lt. 32, the error is
c                          considered to be non-fatal and uliber returns
c                          after printing the error message.  if ierr
c                          .ge. 32 the error is considered fatal, and
c                          uliber stops after printing the message.
c                        messg
c                          the error message to be printed.
c                        nmessg
c                          the length of the message, in characters.
c
      integer:: nmessg
      character(*):: messg
      integer,parameter:: erunit=6,prunit=6
c
c erunit should be set to the local unit number for error messages.
c
c      data erunit/6/,prunit/6/
c
c      if (erunit .eq. 0) write(prunit,1000)
c
c 1000 format(50h1uliber, a subroutine to print error messages, has/
c     1       50h been called, but no local implementation of      /
c     2       50h uliber has been provided.  to properly implement /
c     3       50h this subroutine for the local machine and        /
c     4       50h environment, please see the comments in uliber.  /)
c
c replace the if statement and format statement above with the following
c code where $ncpwd should be replaced with the number of characters
c that can be stored in one integer word, and $n should be replaced by
c the value of 1+(79/$ncpwd).
c
       mm=1+(nmessg-1)/8
       write(erunit,1000) ierr,messg
1000   format(' ****error #' ,i5,a)
c
   10 if (ierr .ge. 32) stop
      return
      end

c
c**********************************************************************
c
      function factrl(n)
      integer n
      real factrl
*------------------------------------------------------
*     uses gammln
*     returns the value of n! as a floating point number
*-------------------------------------------------------

      integer j, ntop
      real a(33), gammln
      save ntop, a
      data ntop, a(1)/0, 1./
      if(n .lt. 0) then
         write(*,*) 'negative factorial in factrl'
      else if (n .le. ntop)then
         factrl = a(n+1)
      else if (n .le. 32) then
         do j = ntop+1, n
            a(j+1) = j * a(j)
         end do
         ntop = n
         factrl = a(n+1)
      else
         factrl = exp(gammln(n+1.))
      end if

      return
      end

c
c*****************************************************************
c
      function gammln(xx)
      real gammln, xx
c         Returns the value ln(gamma(xx)) for xx > 0.
      integer j
      double precision ser, stp, tmp, x, y, cof(6)
c     internal arithmetic will be done in double precision,
c     a nicety that you can omit if five figure accuracy is good enough
      save cof, stp
      data cof, stp/76.18009172947146d0,-86.50532032941677d0,
     .   24.01409824083091d0,-1.231739572450155d0,.1208650973866179d-2,
     .   -.5395239384953d-5,2.5066282746310005d0/
      x = xx
      y = x
      tmp = x + 5.5d0
      tmp = (x + 0.5d0) * log(tmp) - tmp
      ser=1.000000000190015d0
      do j = 1, 6
         y = y + 1.d0
         ser = ser + cof(j) / y
      end do
      gammln = tmp + log(stp * ser / x)
      return
      end


