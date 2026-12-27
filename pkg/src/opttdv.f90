! Optimise the Total Differential Value (TDV) of a partition.
! Written for vegsoup after the formula in Monteiro-Henriques (2025),
! Vegetation Classification and Survey 6: 99-127.
! Each iteration carries out the best of all reassignments of a single plot,
! as in optindval.
!
      subroutine opttdv(pa,numplt,numspc,clusid,numcls,maxitr,minsiz, &
                        numitr,tdv,cnt,clssiz)

      implicit none

!* passed in/out

      integer numplt
      integer numspc
      integer numcls
      integer pa(numplt,numspc)
      integer clusid(numplt)
      integer maxitr
      integer minsiz
      integer numitr
      double precision tdv

!* scratch arrays, number of occurrences and number of plots in clusters

      integer cnt(numcls,numspc)
      integer clssiz(numcls)

!* local, improvements smaller than eps are rounding errors

      double precision, parameter :: eps = 1.0d-10
      double precision best
      double precision val
      integer i,j,k,s
      integer mvefrm
      integer moveto
      integer plttrn

      cnt = 0
      clssiz = 0
      do i=1,numplt
        clssiz(clusid(i)) = clssiz(clusid(i)) + 1
      end do
      do s=1,numspc
        do i=1,numplt
          cnt(clusid(i),s) = cnt(clusid(i),s) + pa(i,s)
        end do
      end do

      call caltdv(cnt,clssiz,numplt,numspc,numcls,tdv)
      numitr = 0

      do k=1,maxitr
        best = tdv
        plttrn = 0
        moveto = 0
        do i=1,numplt
          call rchkusr()
          mvefrm = clusid(i)
          if (clssiz(mvefrm) .le. minsiz) cycle
          do j=1,numcls
            if (j .eq. mvefrm) cycle
            call mveplt(i,mvefrm,j,pa,cnt,clssiz,numplt,numspc,numcls)
            call caltdv(cnt,clssiz,numplt,numspc,numcls,val)
            if (val .gt. best + eps) then
              best = val
              plttrn = i
              moveto = j
            endif
            call mveplt(i,j,mvefrm,pa,cnt,clssiz,numplt,numspc,numcls)
          end do
        end do

        if (plttrn .eq. 0) return

        call mveplt(plttrn,clusid(plttrn),moveto,pa,cnt,clssiz,       &
                    numplt,numspc,numcls)
        clusid(plttrn) = moveto
        tdv = best
        numitr = k
      end do

      return

      end

!********************* mveplt ****************************
! update counts for plot i moving from one cluster to another

      subroutine mveplt(i,mvefrm,moveto,pa,cnt,clssiz,numplt,numspc,  &
                        numcls)

      implicit none

      integer i,mvefrm,moveto,numplt,numspc,numcls
      integer pa(numplt,numspc)
      integer cnt(numcls,numspc)
      integer clssiz(numcls)
      integer s

      clssiz(mvefrm) = clssiz(mvefrm) - 1
      clssiz(moveto) = clssiz(moveto) + 1
      do s=1,numspc
        cnt(mvefrm,s) = cnt(mvefrm,s) - pa(i,s)
        cnt(moveto,s) = cnt(moveto,s) + pa(i,s)
      end do

      return

      end

!********************* caltdv ****************************
! mean differential value of all species

      subroutine caltdv(cnt,clssiz,numplt,numspc,numcls,tdv)

      implicit none

      integer numplt,numspc,numcls
      integer cnt(numcls,numspc)
      integer clssiz(numcls)
      double precision tdv
      double precision dif
      integer empty
      integer numocc
      integer j,s

      tdv = 0.0d0
      do s=1,numspc
!       plots in clusters without the species
        empty = 0
        numocc = 0
        do j=1,numcls
          if (cnt(j,s) .gt. 0) then
            numocc = numocc + 1
          else
            empty = empty + clssiz(j)
          endif
        end do
        if (empty .eq. 0) cycle

        dif = 0.0d0
        do j=1,numcls
          if (cnt(j,s) .gt. 0) then
            dif = dif + dble(cnt(j,s)) / dble(clssiz(j)) *            &
                  dble(empty) / dble(numplt - clssiz(j))
          endif
        end do
        tdv = tdv + dif / dble(numocc)
      end do
      tdv = tdv / dble(numspc)

      return

      end
