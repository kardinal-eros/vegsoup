! Optimise the indicator values of Dufrene and Legendre (1997) of a partition.
! Algorithm of package optpart, version 3.0-3, by David W. Roberts, GPL (>= 2).
! Each iteration carries out the best of all reassignments of a single plot. In
! the original the best move was lost unless it was found for the last plot.
!
! Rewritten for vegsoup. The original calculated the indicator values of all
! species in all clusters again for each reassignment. If a plot moves from one
! cluster to another only these two clusters change. For species that are not in
! the plot the change is the same for all plots of a cluster, so that it is
! calculated once for each pair of clusters. The results are the same. If several
! reassignments are equally good the first is carried out, where in the original
! rounding errors decided.
!
! The species of plot i are spc(ptr(i)) to spc(ptr(i + 1) - 1), val has their
! abundances.
!
      subroutine optindval(ptr,spc,val,numocc,numplt,numspc,clusid,    &
                        numcls,maxitr,minsiz,sums,numitr,abu,occ,      &
                        clssiz,totabu,top,sumind,crtpr)

      implicit none

!* passed in/out

      integer numocc
      integer numplt
      integer numspc
      integer numcls
      integer ptr(numplt+1)
      integer spc(numocc)
      double precision val(numocc)
      integer clusid(numplt)
      integer maxitr
      integer minsiz
      integer numitr
      double precision sums(0:maxitr)

!* scratch arrays, sums of abundances, number of occurrences and number of plots
!* in clusters, sums of mean abundances, clusters with the three highest indicator
!* values of a species, criterion for all reassignments, and indicator values of
!* species for the current pair of clusters

      double precision abu(numspc,numcls)
      integer occ(numspc,numcls)
      integer clssiz(numcls)
      double precision totabu(numspc)
      integer top(3,numspc)
      double precision sumind(numcls,numplt)
      double precision crtpr(numspc)

!* local, improvements smaller than eps are rounding errors

      double precision, parameter :: eps = 1.0d-10
      double precision base
      double precision best
      double precision total
      integer i,j,k,l,s
      integer mvefrm
      integer moveto
      integer plttrn

      numitr = maxitr

      do k=0,maxitr
!       sums are calculated anew, rounding errors do not accumulate
        call indsum(ptr,spc,val,numocc,numplt,numspc,clusid,numcls,    &
                    abu,occ,clssiz,totabu,top,base)
        sums(k) = base
        if (k .eq. maxitr) return

        do mvefrm=1,numcls
!         clusters must not become empty
          if (clssiz(mvefrm) .le. max(minsiz,1)) cycle
          do moveto=1,numcls
            if (moveto .eq. mvefrm) cycle
            call rchkusr()

            total = 0.0d0
            do s=1,numspc
              crtpr(s) = indmov(s,0.0d0,0)
              total = total + crtpr(s)
            end do

            do i=1,numplt
              if (clusid(i) .ne. mvefrm) cycle
              sumind(moveto,i) = total
              do l=ptr(i),ptr(i+1)-1
                s = spc(l)
                sumind(moveto,i) = sumind(moveto,i) - crtpr(s) +       &
                                   indmov(s,val(l),1)
              end do
            end do
          end do
        end do

        best = base
        plttrn = 0
        moveto = 0
        do i=1,numplt
          if (clssiz(clusid(i)) .le. max(minsiz,1)) cycle
          do j=1,numcls
            if (j .eq. clusid(i)) cycle
            if (sumind(j,i) .gt. best + eps) then
              best = sumind(j,i)
              plttrn = i
              moveto = j
            endif
          end do
        end do

        if (plttrn .eq. 0) then
          numitr = k + 1
          return
        endif
        clusid(plttrn) = moveto
      end do

      return

      contains

!********************* indmov ****************************
! highest indicator value of species s after a plot was moved from cluster
! mvefrm to moveto, x is the abundance of the species in this plot, n is 1 if
! the species occurs there and 0 otherwise

      double precision function indmov(s,x,n)

      integer, intent(in) :: s,n
      double precision, intent(in) :: x
      double precision frm
      double precision to
      double precision rest
      double precision high
      integer c,t

      indmov = 0.0d0
      if (totabu(s) .le. 0.0d0) return

!     mean abundances in the two clusters
      frm = 0.0d0
      to = 0.0d0
      if (occ(s,mvefrm) .gt. n)                                        &
        frm = (abu(s,mvefrm) - x) / dble(clssiz(mvefrm) - 1)
      if (occ(s,moveto) + n .gt. 0)                                    &
        to = (abu(s,moveto) + x) / dble(clssiz(moveto) + 1)

!     and in all others
      rest = totabu(s) - abu(s,mvefrm) / dble(clssiz(mvefrm))          &
                       - abu(s,moveto) / dble(clssiz(moveto))

      high = max(frm * dble(occ(s,mvefrm) - n) /                       &
                 dble(clssiz(mvefrm) - 1),                             &
                 to * dble(occ(s,moveto) + n) /                        &
                 dble(clssiz(moveto) + 1))
      do t=1,3
        c = top(t,s)
        if (c .eq. 0) exit
        if (c .eq. mvefrm .or. c .eq. moveto) cycle
        high = max(high, abu(s,c) / dble(clssiz(c)) *                  &
                         dble(occ(s,c)) / dble(clssiz(c)))
        exit
      end do

      indmov = high / (frm + to + rest)

      end function indmov

      end

!********************* indsum ****************************
! sums for clusters, and the sum of the highest indicator values of all species

      subroutine indsum(ptr,spc,val,numocc,numplt,numspc,clusid,       &
                        numcls,abu,occ,clssiz,totabu,top,base)

      implicit none

      integer numocc,numplt,numspc,numcls
      integer ptr(numplt+1)
      integer spc(numocc)
      double precision val(numocc)
      integer clusid(numplt)
      double precision abu(numspc,numcls)
      integer occ(numspc,numcls)
      integer clssiz(numcls)
      double precision totabu(numspc)
      integer top(3,numspc)
      double precision base
      double precision high(3)
      double precision x
      integer i,j,l,s,t

      abu = 0.0d0
      occ = 0
      clssiz = 0
      do i=1,numplt
        j = clusid(i)
        clssiz(j) = clssiz(j) + 1
        do l=ptr(i),ptr(i+1)-1
          s = spc(l)
          abu(s,j) = abu(s,j) + val(l)
          occ(s,j) = occ(s,j) + 1
        end do
      end do

      base = 0.0d0
      do s=1,numspc
        totabu(s) = 0.0d0
        high = 0.0d0
        top(:,s) = 0
        do j=1,numcls
          if (occ(s,j) .eq. 0) cycle
          x = abu(s,j) / dble(clssiz(j))
          totabu(s) = totabu(s) + x
          x = x * dble(occ(s,j)) / dble(clssiz(j))
          do t=1,3
            if (x .gt. high(t)) then
              high(t+1:3) = high(t:2)
              top(t+1:3,s) = top(t:2,s)
              high(t) = x
              top(t,s) = j
              exit
            endif
          end do
        end do
        if (totabu(s) .gt. 0.0d0) base = base + high(1) / totabu(s)
      end do

      return

      end
