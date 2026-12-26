! Taken from package optpart, version 3.0-3, by David W. Roberts, GPL (>= 2)
! Modified for vegsoup: the best move of each iteration is carried out, it was
! lost before unless it was found for the last plot. Cluster sizes are kept in
! array clssiz, because clcdul overwrites clstab.
!
      subroutine optindval(veg,numplt,numspc,clusid,numcls,  &
                        relfrq,relabu,indval,indcls,clstab,  &
                        maxcls,sumind,maxitr,minsiz,sums,    &
                        numitr,tmpclu)
 
!* passed in/out
 
      integer numplt
      integer numspc
      integer clusid(numplt)
      integer numcls
      integer maxitr
      integer minsiz
      integer numitr
      double precision veg(numplt,numspc)
      double precision sums(0:maxitr)
 
!* passed through to clcdul
 
      double precision relfrq(numspc,numcls)
      double precision relabu(numspc,numcls)
      double precision indval(numspc,numcls)
      double precision indcls(numspc)
      double precision sumind
      integer clstab(numcls)
      integer maxcls(numspc)
 
!* scratch arrays
 
      integer tmpclu(numplt)

!* local
 
      double precision base
      integer moveto
      integer mvefrm
      integer plttrn
      integer flag
      integer clssiz(numcls)
 
!********************* one ******************************
 
      call clcdul(veg,numplt,numspc,clusid,numcls,relfrq,relabu,   &
                  indval,indcls,clstab,maxcls,sumind)

      base = sumind
      numitr = maxitr
      sums(0) = sumind

      do i=1,numcls
        clssiz(i) = 0
      end do    

      do i=1,numplt
        clssiz(clusid(i)) = clssiz(clusid(i)) + 1
      end do   
 
      do k=1,maxitr
        flag = 0
        mvefrm = 0
        moveto = 0
        plttrn = 0
        do i=1,numplt
          do j=1,numplt
            tmpclu(j) = clusid(j)
          end do  
 
          do j=1,numcls
            if (j .eq. clusid(i)) cycle
            if (clssiz(clusid(i)) .le. minsiz) cycle
            tmpclu(i) = j
            call clcdul(veg,numplt,numspc,tmpclu,numcls,relfrq,     &
                        relabu,indval,indcls,clstab,maxcls,sumind)
            if (sumind .gt. base) then
              base = sumind
              moveto = tmpclu(i)
              mvefrm = clusid(i)
              plttrn = i
              flag = 1
            endif
          end do   
        end do  
 
        if (flag .eq. 1) then
          clusid(plttrn) = moveto
          clssiz(moveto) = clssiz(moveto) + 1
          clssiz(mvefrm) = clssiz(mvefrm) - 1
          sums(k) = base
          sumind = base
        else
          numitr = k 
          return
        endif
      end do   
 
      return
 
      end
