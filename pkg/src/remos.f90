! Reallocate plots with negative silhouette widths, algorithms REMOS1 and
! REMOS2 of Lengyel, Roberts & Botta-Dukat (2021).
!
! Each iteration evaluates a partition and then moves either the plot of lowest
! silhouette width (method 1) or all plots of silhouette width below lim
! (method 2) to their neighbour clusters. It ends if no silhouette width is
! below lim or if a partition is met again. The result is the partition with
! the fewest negative silhouette widths, among those the one with the lowest
! absolute sum of negative silhouette widths, among those the first.
!
! Sums of distances are updated for the plots that are moved. As the next
! partition depends only on the current one, repetitions are found by comparing
! with a single partition, that is replaced after 1, 2, 4, 8, ... iterations
! (Brent 1980). This takes some more iterations than to compare with all
! previous partitions, but does not change the result.
!
      subroutine remos(dis,clusid,numplt,numclu,lim,method,maxitr,    &
                 numitr,bstitr,numneg,sumneg,sumdis,clssiz,width,     &
                 neighb,curid,oldid)

      implicit none

!* passed in/out, clusid returns the selected partition, numneg and sumneg its
!* number and absolute sum of negative silhouette widths, bstitr the iteration

      integer numplt,numclu
      integer method
      integer maxitr
      integer numitr
      integer bstitr
      integer numneg
      integer clusid(numplt)
      double precision dis(numplt,numplt)
      double precision lim
      double precision sumneg

!* scratch arrays, sums of distances of plots to the members of clusters,
!* number of plots in clusters, silhouette widths, neighbour clusters,
!* current partition and partition to compare with

      double precision sumdis(numclu,numplt)
      integer clssiz(numclu)
      double precision width(numplt)
      integer neighb(numplt)
      integer curid(numplt)
      integer oldid(numplt)

!* local, differences smaller than eps are rounding errors, sums are
!* calculated anew after a number of moves

      double precision, parameter :: eps = 1.0d-10
      double precision small
      double precision sumwid
      integer i
      integer nneg
      integer nmoved
      integer power,length
      integer worst

      small = eps * maxval(dis)
      curid = clusid
      oldid = clusid
      power = 1
      length = 0
      nmoved = 0
      numitr = 0
      bstitr = 0
      numneg = 0
      sumneg = 0.0d0

      call sumclu(dis,curid,numplt,numclu,sumdis,clssiz)

      do while (numitr .lt. maxitr)
        call rchkusr()

!* silhouette widths are not defined for a single cluster

        if (count(clssiz .gt. 0) .lt. 2) return

        numitr = numitr + 1
        call silwid(curid,numplt,numclu,sumdis,clssiz,small,width,    &
                    neighb)

        nneg = 0
        sumwid = 0.0d0
        worst = 1
        do i=1,numplt
          if (abs(width(i)) .lt. eps) width(i) = 0.0d0
          if (width(i) .lt. 0.0d0) then
            nneg = nneg + 1
            sumwid = sumwid - width(i)
          endif
          if (width(i) .lt. width(worst) - eps) worst = i
        end do

        if (bstitr .eq. 0 .or. nneg .lt. numneg .or.                  &
            (nneg .eq. numneg .and. sumwid .lt. sumneg - eps)) then
          bstitr = numitr
          numneg = nneg
          sumneg = sumwid
          clusid = curid
        endif

        if (minval(width) .ge. lim) return

        if (method .eq. 1) then
          call mvplt(dis,curid,numplt,numclu,sumdis,clssiz,worst,     &
                     neighb(worst))
          nmoved = nmoved + 1
        else
          do i=1,numplt
            if (width(i) .lt. lim) then
              call mvplt(dis,curid,numplt,numclu,sumdis,clssiz,i,     &
                         neighb(i))
              nmoved = nmoved + 1
            endif
          end do
        endif

        if (nmoved .ge. 10 * numplt) then
          call sumclu(dis,curid,numplt,numclu,sumdis,clssiz)
          nmoved = 0
        endif

        if (all(curid .eq. oldid)) return
        length = length + 1
        if (length .eq. power) then
          oldid = curid
          if (power .le. huge(power) - power) power = 2 * power
          length = 0
        endif
      end do

      return

      end

!********************* mvplt ****************************
! move plot i to cluster moveto

      subroutine mvplt(dis,clusid,numplt,numclu,sumdis,clssiz,i,moveto)

      implicit none

      integer numplt,numclu
      double precision dis(numplt,numplt)
      integer clusid(numplt)
      double precision sumdis(numclu,numplt)
      integer clssiz(numclu)
      integer i,moveto
      integer mvefrm
      integer k

      mvefrm = clusid(i)
      do k=1,numplt
        if (k .eq. i) cycle
        sumdis(mvefrm,k) = sumdis(mvefrm,k) - dis(k,i)
        sumdis(moveto,k) = sumdis(moveto,k) + dis(k,i)
      end do
      clssiz(mvefrm) = clssiz(mvefrm) - 1
      clssiz(moveto) = clssiz(moveto) + 1
      clusid(i) = moveto

      return

      end

!********************* silwid ****************************
! silhouette widths and neighbour clusters, there are at least two clusters
! with members, silhouette width is zero for clusters of a single plot

      subroutine silwid(clusid,numplt,numclu,sumdis,clssiz,small,     &
                        width,neighb)

      implicit none

      integer numplt,numclu
      integer clusid(numplt)
      double precision sumdis(numclu,numplt)
      integer clssiz(numclu)
      double precision small
      double precision width(numplt)
      integer neighb(numplt)
      double precision a,b
      double precision avg
      integer i,j

      do i=1,numplt
        b = huge(b)
        neighb(i) = 0
        do j=1,numclu
          if (j .eq. clusid(i) .or. clssiz(j) .eq. 0) cycle
          avg = sumdis(j,i) / clssiz(j)
          if (neighb(i) .eq. 0 .or. avg .lt. b - small) then
            b = avg
            neighb(i) = j
          endif
        end do

        width(i) = 0.0d0
        if (clssiz(clusid(i)) .gt. 1) then
          a = sumdis(clusid(i),i) / (clssiz(clusid(i)) - 1)
          if (max(a,b) .gt. small) width(i) = (b - a) / max(a,b)
        endif
      end do

      return

      end
