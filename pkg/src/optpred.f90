! Optimise the leave-one-out prediction of species lists by a partition.
! Written for vegsoup.
! Plots are visited in turn, each is moved to the cluster that increases the
! total score most, until no plot moves.
!
! The score is the log-likelihood of presences and absences of all species in
! all plots. The probability of a species is its frequency in the cluster of
! the plot, calculated without the plot itself and shrunken towards the
! frequency in the whole data set. The shrinkage counts as many plots as given
! by shrink, which is chosen from a grid as to maximise the score.
!
! If crtrn is 2 the score is the log marginal likelihood of a beta-binomial
! model instead. The frequency of a species in a cluster is integrated out, its
! prior has the frequency in the whole data set as mean and shrink as strength.
!
! Other values of crtrn are criteria without shrinkage, shrink is returned as 0:
! 3 maximum likelihood, 4 marginal likelihood with prior beta(1/2, 1/2),
! 5 stochastic complexity of Gyllenberg et al. (1997, equation 4.8), with prior
! beta(1, 1) and the number of ways to assign plots to clusters, 6 number of
! correct predictions of Gower (1974).
!
! If usewgt is not 0 the location of plots counts too. The sum of weights wgt of
! all pairs of plots in the same cluster is added to the score.
!
      subroutine optpred(pa,numplt,numspc,clusid,numcls,maxitr,       &
                         numitr,start,score,shrink,cnt,clssiz,spctot, &
                         clsscr,usewgt,wgt,nbr,crtrn)

      implicit none

!* passed in/out

      integer numplt
      integer numspc
      integer numcls
      integer pa(numspc,numplt)
      integer clusid(numplt)
      integer maxitr
      integer numitr
      double precision start
      double precision score
      double precision shrink
      integer usewgt
      integer crtrn
      double precision wgt(numplt,*)

!* scratch arrays, occurrences in clusters and number of plots in clusters,
!* occurrences in the data set and scores of clusters, sums of weights of
!* the neighbours in each cluster

      integer cnt(numspc,numcls)
      integer clssiz(numcls)
      integer spctot(numspc)
      double precision clsscr(numcls)
      double precision nbr(numcls)

!* local, improvements smaller than eps are rounding errors

      double precision, parameter :: eps = 1.0d-9
      double precision best
      double precision scrfrm,scrto,gain
      double precision bstfrm,bstto
      integer i,j,k,l
      integer mvefrm
      integer moveto
      integer nummve

      cnt = 0
      clssiz = 0
      do i=1,numplt
        j = clusid(i)
        clssiz(j) = clssiz(j) + 1
        cnt(:,j) = cnt(:,j) + pa(:,i)
      end do
      spctot = sum(cnt,dim=2)

      numitr = 0
      call tunshr(cnt,clssiz,spctot,numplt,numspc,numcls,clsscr,      &
                  shrink,score,crtrn)
      start = score

      do k=1,maxitr
        nummve = 0
        do i=1,numplt
          call rchkusr()
          mvefrm = clusid(i)
          moveto = mvefrm
          best = eps
          bstfrm = 0.0d0
          bstto = 0.0d0

          nbr = 0.0d0
          if (usewgt .ne. 0) then
            do l=1,numplt
              if (l .ne. i) nbr(clusid(l)) = nbr(clusid(l)) + wgt(l,i)
            end do
          endif

          cnt(:,mvefrm) = cnt(:,mvefrm) - pa(:,i)
          clssiz(mvefrm) = clssiz(mvefrm) - 1
          call scrcls(cnt(1,mvefrm),clssiz(mvefrm),spctot,numplt,     &
                      numspc,shrink,scrfrm,crtrn)

          do j=1,numcls
            if (j .eq. mvefrm) cycle
            cnt(:,j) = cnt(:,j) + pa(:,i)
            call scrcls(cnt(1,j),clssiz(j)+1,spctot,numplt,numspc,    &
                        shrink,scrto,crtrn)
            cnt(:,j) = cnt(:,j) - pa(:,i)
            gain = scrfrm + scrto - clsscr(mvefrm) - clsscr(j)
            if (usewgt .ne. 0) gain = gain + nbr(j) - nbr(mvefrm)
            if (gain .gt. best) then
              best = gain
              bstfrm = scrfrm
              bstto = scrto
              moveto = j
            endif
          end do

          cnt(:,moveto) = cnt(:,moveto) + pa(:,i)
          clssiz(moveto) = clssiz(moveto) + 1
          if (moveto .ne. mvefrm) then
            clusid(i) = moveto
            clsscr(mvefrm) = bstfrm
            clsscr(moveto) = bstto
            nummve = nummve + 1
          endif
        end do

        if (nummve .eq. 0) return
        numitr = k
        call tunshr(cnt,clssiz,spctot,numplt,numspc,numcls,clsscr,    &
                    shrink,score,crtrn)
      end do

      return

      end

!********************* tunshr ****************************
! choose the shrinkage and calculate the scores of all clusters

      subroutine tunshr(cnt,clssiz,spctot,numplt,numspc,numcls,       &
                        clsscr,shrink,score,crtrn)

      implicit none

      integer numplt,numspc,numcls
      integer crtrn
      integer cnt(numspc,numcls)
      integer clssiz(numcls)
      integer spctot(numspc)
      double precision clsscr(numcls)
      double precision shrink
      double precision score

      integer, parameter :: numgrd = 13
      double precision, parameter :: grid(numgrd) = (/ 0.25d0, 0.5d0, &
        1.0d0, 1.5d0, 2.0d0, 3.0d0, 4.0d0, 6.0d0, 8.0d0, 12.0d0,      &
        20.0d0, 40.0d0, 100.0d0 /)
      double precision total
      integer i,j

      do i=1,numgrd
        do j=1,numcls
          call scrcls(cnt(1,j),clssiz(j),spctot,numplt,numspc,        &
                      grid(i),clsscr(j),crtrn)
        end do
        total = sum(clsscr)
        if (i .eq. 1 .or. total .gt. score) then
          score = total
          shrink = grid(i)
        endif
!       nothing to choose
        if (crtrn .gt. 2) then
          shrink = 0.0d0
          return
        endif
      end do

      do j=1,numcls
        call scrcls(cnt(1,j),clssiz(j),spctot,numplt,numspc,shrink,   &
                    clsscr(j),crtrn)
      end do

      return

      end

!********************* scrcls ****************************
! score of a single cluster, crtrn 1: each of its plots left out in turn,
! crtrn 2: marginal likelihood, others see above

      subroutine scrcls(cnt,num,spctot,numplt,numspc,shrink,score,    &
                        crtrn)

      implicit none

      integer numplt,numspc
      integer cnt(numspc)
      integer num
      integer crtrn
      integer spctot(numspc)
      double precision shrink
      double precision score
      double precision frq
      double precision den
      double precision prs,absn
      integer s

      score = 0.0d0
      if (num .eq. 0) return

      if (crtrn .eq. 2) then
        do s=1,numspc
          frq = (dble(spctot(s)) + 0.5d0) / dble(numplt + 1)
          prs = shrink * frq
          absn = shrink * (1.0d0 - frq)
          if (cnt(s) .gt. 0) score = score +                          &
              log_gamma(dble(cnt(s)) + prs) - log_gamma(prs)
          if (cnt(s) .lt. num) score = score +                        &
              log_gamma(dble(num - cnt(s)) + absn) - log_gamma(absn)
        end do
        score = score + dble(numspc) *                                &
                (log_gamma(shrink) - log_gamma(dble(num) + shrink))
        return
      endif

      select case (crtrn)
      case (3)
        den = dble(num)
        do s=1,numspc
          if (cnt(s) .gt. 0 .and. cnt(s) .lt. num) score = score +    &
              dble(cnt(s)) * log(dble(cnt(s)) / den) +                &
              dble(num - cnt(s)) * log(1.0d0 - dble(cnt(s)) / den)
        end do
        return
      case (4)
        do s=1,numspc
          score = score + log_gamma(dble(cnt(s)) + 0.5d0) +           &
                  log_gamma(dble(num - cnt(s)) + 0.5d0)
        end do
!       log(beta(1/2, 1/2)) is log(pi)
        score = score - dble(numspc) * (log_gamma(dble(num) + 1.0d0)  &
                + 2.0d0 * log_gamma(0.5d0))
        return
      case (5)
        do s=1,numspc
          score = score + log_gamma(dble(cnt(s)) + 1.0d0) +           &
                  log_gamma(dble(num - cnt(s)) + 1.0d0)
        end do
        score = score + log_gamma(dble(num) + 1.0d0) -                &
                dble(numspc) * log_gamma(dble(num) + 2.0d0)
        return
      case (6)
        do s=1,numspc
          score = score + dble(max(cnt(s), num - cnt(s)))
        end do
        return
      end select

      den = dble(num - 1) + shrink

      do s=1,numspc
!       plots with the species
        if (cnt(s) .gt. 0) then
          frq = (dble(spctot(s)) - 0.5d0) / dble(numplt)
          score = score + dble(cnt(s)) *                              &
                  log((dble(cnt(s) - 1) + shrink * frq) / den)
        endif
!       plots without the species
        if (cnt(s) .lt. num) then
          frq = (dble(spctot(s)) + 0.5d0) / dble(numplt)
          score = score + dble(num - cnt(s)) *                        &
                  log(1.0d0 - (dble(cnt(s)) + shrink * frq) / den)
        endif
      end do

      return

      end
