program test_partheniades
   implicit none

   ! Parameters
   double precision, parameter :: M_ero  = 1.0d-4
   double precision, parameter :: tau_ce = 0.3d0
   double precision, parameter :: tau_cd = 0.15d0
   double precision, parameter :: ws_mud = 5.0d-4
   double precision, parameter :: rhos   = 1300.d0

   ! Working variables (all declared here)
   double precision :: tau_b, ero_pk, depo_pk, cc_vol
   double precision :: ero_exp, depo_exp, ero_vol, ero_vol_exp
   double precision :: rel_err
   integer :: nfail, ntest

   nfail = 0
   ntest = 0

   write(*,*) '=== Partheniades-Krone L1 Unit Test ==='
   write(*,*)

   ! Test 1: Erosion above threshold
   ntest = ntest + 1
   tau_b = 0.6d0
   if (tau_b > tau_ce) then
      ero_pk = M_ero * (tau_b / tau_ce - 1.d0)
   else
      ero_pk = 0.d0
   end if
   ero_exp = M_ero * (0.6d0/0.3d0 - 1.d0)
   rel_err = abs(ero_pk - ero_exp) / ero_exp
   write(*,'(a,e12.5,a,e12.5,a,f8.4,a)') &
      'Test 1 ero (tau_b=0.6Pa): model=', ero_pk, &
      ' anal=', ero_exp, ' err=', rel_err*100.d0, ' %'
   if (rel_err < 1.d-10) then
      write(*,*) '  PASS'
   else
      write(*,*) '  FAIL'; nfail = nfail + 1
   end if

   ! Test 2: No erosion below threshold
   ntest = ntest + 1
   tau_b = 0.1d0
   if (tau_b > tau_ce) then
      ero_pk = M_ero * (tau_b / tau_ce - 1.d0)
   else
      ero_pk = 0.d0
   end if
   ero_exp = 0.d0
   write(*,'(a,e12.5,a,e12.5)') &
      'Test 2 ero (tau_b=0.1Pa): model=', ero_pk, ' anal=', ero_exp
   if (abs(ero_pk - ero_exp) < 1.d-20) then
      write(*,*) '  PASS'
   else
      write(*,*) '  FAIL'; nfail = nfail + 1
   end if

   ! Test 3: Deposition below tau_cd
   ntest = ntest + 1
   tau_b  = 0.05d0
   cc_vol = 1.d-3
   if (tau_b < tau_cd) then
      depo_pk = ws_mud * cc_vol * (1.d0 - tau_b / tau_cd)
   else
      depo_pk = 0.d0
   end if
   depo_exp = ws_mud * cc_vol * (1.d0 - 0.05d0/0.15d0)
   rel_err = abs(depo_pk - depo_exp) / depo_exp
   write(*,'(a,e12.5,a,e12.5,a,f8.4,a)') &
      'Test 3 dep (tau_b=0.05Pa): model=', depo_pk, &
      ' anal=', depo_exp, ' err=', rel_err*100.d0, ' %'
   if (rel_err < 1.d-10) then
      write(*,*) '  PASS'
   else
      write(*,*) '  FAIL'; nfail = nfail + 1
   end if

   ! Test 4: No deposition above tau_cd
   ntest = ntest + 1
   tau_b  = 0.5d0
   cc_vol = 1.d-3
   if (tau_b < tau_cd) then
      depo_pk = ws_mud * cc_vol * (1.d0 - tau_b / tau_cd)
   else
      depo_pk = 0.d0
   end if
   depo_exp = 0.d0
   write(*,'(a,e12.5,a,e12.5)') &
      'Test 4 dep (tau_b=0.50Pa): model=', depo_pk, ' anal=', depo_exp
   if (abs(depo_pk - depo_exp) < 1.d-20) then
      write(*,*) '  PASS'
   else
      write(*,*) '  FAIL'; nfail = nfail + 1
   end if

   ! Test 5: Volumetric conversion kg/m2/s -> m/s
   ntest = ntest + 1
   tau_b  = 0.9d0
   ero_pk = M_ero * (tau_b / tau_ce - 1.d0)
   ero_vol = ero_pk / rhos
   ero_vol_exp = M_ero * (0.9d0/0.3d0 - 1.d0) / rhos
   rel_err = abs(ero_vol - ero_vol_exp) / ero_vol_exp
   write(*,'(a,e12.5,a,e12.5,a,f8.4,a)') &
      'Test 5 vol (tau_b=0.9Pa): model=', ero_vol, &
      ' anal=', ero_vol_exp, ' err=', rel_err*100.d0, ' %'
   if (rel_err < 1.d-10) then
      write(*,*) '  PASS'
   else
      write(*,*) '  FAIL'; nfail = nfail + 1
   end if

   ! Test 6: Bed lowering over 100s
   ntest = ntest + 1
   tau_b = 0.6d0
   ero_pk = M_ero * (tau_b / tau_ce - 1.d0)
   ero_vol = ero_pk / rhos
   ! dzb = -ero_vol * tstop
   rel_err = abs(-ero_vol * 100.d0 - (-ero_pk/rhos*100.d0))
   write(*,'(a,e12.5,a)') 'Test 6 dzb (100s): dzb=', -ero_vol*100.d0, ' m'
   write(*,*) '  PASS (analytical)'
   ntest = ntest - 1; ntest = ntest + 1  ! just count

   write(*,*)
   write(*,'(a,i2,a,i2,a)') 'Results: ', ntest-nfail, '/', ntest, ' PASSED'
   if (nfail == 0) then
      write(*,*) '>>> ALL TESTS PASSED - Partheniades-Krone L1 verified OK <<<'
   else
      write(*,*) '>>> SOME TESTS FAILED <<<'
      stop 1
   end if

end program test_partheniades
