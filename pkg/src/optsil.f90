! Optimise the silhouette widths of a partition.
! Algorithm of package optpart, version 3.0-3, by David W. Roberts, GPL (>= 2).
! Each iteration carries out the best of all reassignments of a single plot.
!
! Rewritten for vegsoup. The original calculated all mean similarities of plots
! to clusters again for each reassignment. These are now derived from sums that
! differ only by the similarity to the plot that is moved. The results are the
! same. If several reassignments are equally good the first is carried out,
! where in the original rounding errors decided.
!
      subroutine optsil(simptp,clusid,numplt,numclu,maxitr,sils,    &
                 numitr,sumsim,clssiz)

      implicit none

!* passed in/out

      integer numplt
      integer numclu
      integer maxitr
      integer numitr
      integer clusid(numplt)
      double precision simptp(numplt,numplt)
      double precision sils(maxitr)

!* scratch arrays, sums of similarities of plots to the members of clusters,
!* and number of plots in clusters

      double precision sumsim(numclu,numplt)
      integer clssiz(numclu)

!* local, improvements smaller than eps are rounding errors

      double precision, parameter :: eps = 1.0d-10
      double precision base
      double precision best
      double precision totsil
      integer i,j,k
      integer moveto
      integer plttrn

      call sumclu(simptp,clusid,numplt,numclu,sumsim,clssiz)
      call silmov(simptp,clusid,numplt,numclu,sumsim,clssiz,0,0,base)

      do k=1,maxitr
        best = base
        plttrn = 0
        moveto = 0
        do i=1,numplt
          call rchkusr()
          do j=1,numclu
            if (j .eq. clusid(i)) cycle
            call silmov(simptp,clusid,numplt,numclu,sumsim,clssiz,    &
                        i,j,totsil)
            if (totsil .gt. best + eps) then
              best = totsil
              plttrn = i
              moveto = j
            endif
          end do
        end do

        if (plttrn .eq. 0) then
          numitr = k - 1
          return
        endif

        clusid(plttrn) = moveto
        base = best
        sils(k) = base
        call sumclu(simptp,clusid,numplt,numclu,sumsim,clssiz)
      end do

      numitr = maxitr

      return

      end

!********************* sumclu ****************************
! sums of similarities of each plot to all other plots of each cluster

      subroutine sumclu(simptp,clusid,numplt,numclu,sumsim,clssiz)

      implicit none

      integer numplt,numclu
      double precision simptp(numplt,numplt)
      integer clusid(numplt)
      double precision sumsim(numclu,numplt)
      integer clssiz(numclu)
      integer i,k

      clssiz = 0
      sumsim = 0.0d0
      do i=1,numplt
        clssiz(clusid(i)) = clssiz(clusid(i)) + 1
        do k=1,numplt
          if (i .eq. k) cycle
          sumsim(clusid(k),i) = sumsim(clusid(k),i) + simptp(k,i)
        end do
      end do

      return

      end

!********************* silmov ****************************
! sum of silhouette widths if plot mve is moved to cluster moveto,
! mve = 0 for the partition as it is

      subroutine silmov(simptp,clusid,numplt,numclu,sumsim,clssiz,    &
                        mve,moveto,totsil)

      implicit none

      integer numplt,numclu
      double precision simptp(numplt,numplt)
      integer clusid(numplt)
      double precision sumsim(numclu,numplt)
      integer clssiz(numclu)
      integer mve,moveto
      double precision totsil

      double precision a,b
      double precision maxsim
      double precision ownsim
      double precision sim
      integer mvefrm
      integer num
      integer own
      integer i,j

      mvefrm = 0
      if (mve .gt. 0) mvefrm = clusid(mve)
      totsil = 0.0d0

      do i=1,numplt
        own = clusid(i)
        if (i .eq. mve) own = moveto
        ownsim = 0.0d0
        maxsim = 0.0d0

        do j=1,numclu
          sim = sumsim(j,i)
          num = clssiz(j)
          if (j .eq. clusid(i)) num = num - 1
          if (i .ne. mve .and. mve .gt. 0) then
            if (j .eq. mvefrm) then
              sim = sim - simptp(mve,i)
              num = num - 1
            else if (j .eq. moveto) then
              sim = sim + simptp(mve,i)
              num = num + 1
            endif
          endif
!         clusters without other plots have no similarity
          if (num .eq. 0) then
            sim = 0.0d0
          else
            sim = sim / dble(num)
          endif
          if (j .eq. own) then
            ownsim = sim
          else if (sim .gt. maxsim) then
            maxsim = sim
          endif
        end do

!       no similarity to any other cluster, silhouette width is zero
        if (maxsim .le. 0.0d0) cycle
        a = 1.0d0 - ownsim
        b = 1.0d0 - maxsim
        if (max(a,b) .gt. 0.0d0) totsil = totsil + (b - a) / max(a,b)
      end do

      return

      end
