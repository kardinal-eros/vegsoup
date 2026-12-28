! Partitions for a series of cluster numbers that optimise the leave-one-out
! prediction of species lists, and random data to compare them with.
! Written for vegsoup.
!
! The score is that of subroutine optpred. Its logarithms depend only on the
! number of plots with (or without) a species in the cluster and in the data
! set, and on the shrinkage. As many partitions have to be evaluated they are
! tabulated once by subroutine prdtab. All species must occur at least once.
!
!********************* prdtab ****************************
! contributions of the plots of a cluster to the score
! tabprs(c,t,g)	c plots with a species that occurs in t plots of the data set
! tababs(c,t,g)	c plots without a species that occurs in t plots
! tabnum(m,g)	common denominator, cluster of m plots
! g is the index of the shrinkage, see optpred

      subroutine prdtab(numplt,numgrd,grid,tabprs,tababs,tabnum)

      implicit none

      integer numplt
      integer numgrd
      double precision grid(numgrd)
      double precision tabprs(0:numplt,0:numplt,numgrd)
      double precision tababs(0:numplt,0:numplt,numgrd)
      double precision tabnum(0:numplt,numgrd)
      double precision frq
      integer c,t,g

      tabprs = 0.0d0
      tababs = 0.0d0
      tabnum = 0.0d0

      do g=1,numgrd
        do t=1,numplt
          frq = (dble(t) - 0.5d0) / dble(numplt)
          do c=1,t
            tabprs(c,t,g) = dble(c) * log(dble(c-1) + grid(g) * frq)
          end do
          frq = 1.0d0 - (dble(t) + 0.5d0) / dble(numplt)
          do c=1,numplt-t
            tababs(c,t,g) = dble(c) * log(dble(c-1) + grid(g) * frq)
          end do
          tabnum(t,g) = dble(t) * log(dble(t-1) + grid(g))
        end do
      end do

      return

      end

!********************* prdpth ****************************
! optimised partitions for numbers of clusters mincls to maxcls
!
! Each partition is the best one of several starts: the partition given in
! start, the optimised partition of one cluster less with the most profitable
! cluster split and, if back is not 0, the optimised partition of one cluster
! more with the most profitable pair of clusters merged.

      subroutine prdpth(pa,numplt,numspc,mincls,maxcls,start,back,    &
                        numgrd,tabprs,tababs,tabnum,clusid,score)

      implicit none

      integer numplt,numspc
      integer mincls,maxcls
      integer pa(numspc,numplt)
      integer start(numplt,mincls:maxcls)
      integer back
      integer numgrd
      double precision tabprs(0:numplt,0:numplt,numgrd)
      double precision tababs(0:numplt,0:numplt,numgrd)
      double precision tabnum(0:numplt,numgrd)
!     clusid may hold a further start for mincls, 0 if there is none
      integer clusid(numplt,mincls:maxcls)
      double precision score(mincls:maxcls)

      integer, allocatable :: cnt(:,:),clssiz(:),spctot(:)
      integer, allocatable :: cur(:),try(:),bst(:)
      double precision, allocatable :: clsscr(:)
      double precision scr,bstscr
      double precision, external :: prdcls
      integer shr
      integer k
      integer from,to

      allocate(cnt(numspc,maxcls),clssiz(maxcls),spctot(numspc))
      allocate(cur(numplt),try(numplt),bst(numplt),clsscr(maxcls))
      spctot = sum(pa,dim=2)

      score = -huge(1.0d0)
      cur = clusid(:,mincls)
      if (minval(cur) .gt. 0) call improv(mincls)

      do k=mincls,maxcls
        cur = start(:,k)
        call improv(k)
        if (k .gt. mincls) call split(k)
        call rchkusr()
      end do

      if (back .ne. 0) then
        do k=maxcls-1,mincls,-1
          call merge(k)
          call rchkusr()
        end do
        do k=mincls+1,maxcls
          call split(k)
          call rchkusr()
        end do
      endif

      deallocate(cnt,clssiz,spctot,cur,try,bst,clsscr)

      return

      contains

!     count species and plots of the clusters of cur, choose the shrinkage
      subroutine setcls(k)
      integer k
      integer i,j
      cnt(:,1:k) = 0
      clssiz(1:k) = 0
      do i=1,numplt
        j = cur(i)
        cnt(:,j) = cnt(:,j) + pa(:,i)
        clssiz(j) = clssiz(j) + 1
      end do
      call choose(k)
      end subroutine setcls

      subroutine choose(k)
      integer k
      integer j,g
      double precision total
      scr = -huge(1.0d0)
      do g=1,numgrd
        total = 0.0d0
        do j=1,k
          total = total + prdcls(cnt(1,j),clssiz(j),spctot,numplt,    &
                  numspc,tabprs(0,0,g),tababs(0,0,g),tabnum(0,g))
        end do
        if (total .gt. scr) then
          scr = total
          shr = g
        endif
      end do
      do j=1,k
        clsscr(j) = prdcls(cnt(1,j),clssiz(j),spctot,numplt,          &
                    numspc,tabprs(0,0,shr),tababs(0,0,shr),tabnum(0,shr))
      end do
      end subroutine choose

!     optimise cur as subroutine optpred does, keep it if it is the best
      subroutine improv(k)
      integer k
      double precision, parameter :: eps = 1.0d-9
      integer, parameter :: maxitr = 100
      double precision best,scrfrm,scrto,bstfrm,bstto
      integer i,j,itr,mvefrm,moveto,nummve
      call setcls(k)
      do itr=1,maxitr
        nummve = 0
        do i=1,numplt
          mvefrm = cur(i)
          moveto = mvefrm
          best = eps
          bstfrm = 0.0d0
          bstto = 0.0d0
          cnt(:,mvefrm) = cnt(:,mvefrm) - pa(:,i)
          clssiz(mvefrm) = clssiz(mvefrm) - 1
          scrfrm = prdcls(cnt(1,mvefrm),clssiz(mvefrm),spctot,numplt, &
                   numspc,tabprs(0,0,shr),tababs(0,0,shr),tabnum(0,shr))
          do j=1,k
            if (j .eq. mvefrm) cycle
            cnt(:,j) = cnt(:,j) + pa(:,i)
            scrto = prdcls(cnt(1,j),clssiz(j)+1,spctot,numplt,        &
                   numspc,tabprs(0,0,shr),tababs(0,0,shr),tabnum(0,shr))
            cnt(:,j) = cnt(:,j) - pa(:,i)
            if (scrfrm + scrto - clsscr(mvefrm) - clsscr(j) .gt. best) then
              best = scrfrm + scrto - clsscr(mvefrm) - clsscr(j)
              bstfrm = scrfrm
              bstto = scrto
              moveto = j
            endif
          end do
          cnt(:,moveto) = cnt(:,moveto) + pa(:,i)
          clssiz(moveto) = clssiz(moveto) + 1
          if (moveto .ne. mvefrm) then
            cur(i) = moveto
            clsscr(mvefrm) = bstfrm
            clsscr(moveto) = bstto
            nummve = nummve + 1
          endif
        end do
        if (nummve .eq. 0) exit
        call choose(k)
      end do
      if (scr .gt. score(k) + 1.0d-7) then
        score(k) = scr
        clusid(:,k) = cur
      endif
      end subroutine improv

!     start from k - 1 clusters, split the one that gives the best score
      subroutine split(k)
      integer k
      integer j
      bstscr = -huge(1.0d0)
      do j=1,k-1
        try = clusid(:,k-1)
        call halve(j,k)
        cur = try
        call setcls(k)
        if (scr .gt. bstscr) then
          bstscr = scr
          bst = cur
        endif
      end do
      cur = bst
      call improv(k)
      end subroutine split

!     the two most dissimilar plots (Bray-Curtis) of cluster j are seeds,
!     others join the more similar one
      subroutine halve(j,new)
      integer j,new
      integer u,v,a,b
      double precision d,dmax
      dmax = -1.0d0
      a = 0
      b = 0
      do u=1,numplt-1
        if (try(u) .ne. j) cycle
        do v=u+1,numplt
          if (try(v) .ne. j) cycle
          d = braycu(u,v)
          if (d .gt. dmax) then
            dmax = d
            a = u
            b = v
          endif
        end do
      end do
      if (a .eq. 0) return
      do u=1,numplt
        if (try(u) .ne. j .or. u .eq. a .or. u .eq. b) cycle
        if (braycu(u,b) .lt. braycu(u,a)) try(u) = new
      end do
      try(b) = new
      end subroutine halve

      double precision function braycu(u,v)
      integer u,v
      integer n
      n = sum(pa(:,u)) + sum(pa(:,v))
      braycu = 0.0d0
      if (n .gt. 0) braycu = 1.0d0 -                                  &
                    2.0d0 * dble(sum(pa(:,u) * pa(:,v))) / dble(n)
      end function braycu

!     start from k + 1 clusters, merge the pair that gives the best score
      subroutine merge(k)
      integer k
      integer u,v
      double precision d
      cur = clusid(:,k+1)
      call setcls(k+1)
      bstscr = -huge(1.0d0)
      to = 1
      from = 2
      do u=1,k
        do v=u+1,k+1
          cnt(:,u) = cnt(:,u) + cnt(:,v)
          d = prdcls(cnt(1,u),clssiz(u)+clssiz(v),spctot,numplt,      &
              numspc,tabprs(0,0,shr),tababs(0,0,shr),tabnum(0,shr))   &
              - clsscr(u) - clsscr(v)
          cnt(:,u) = cnt(:,u) - cnt(:,v)
          if (d .gt. bstscr) then
            bstscr = d
            to = u
            from = v
          endif
        end do
      end do
      where (cur .eq. from) cur = to
      where (cur .gt. from) cur = cur - 1
      call improv(k)
      end subroutine merge

      end

!********************* prdcls ****************************
! score of a single cluster, each of its plots left out in turn

      double precision function prdcls(cnt,num,spctot,numplt,numspc,  &
                                       tabprs,tababs,tabnum)

      implicit none

      integer numplt,numspc
      integer cnt(numspc)
      integer num
      integer spctot(numspc)
      double precision tabprs(0:numplt,0:numplt)
      double precision tababs(0:numplt,0:numplt)
      double precision tabnum(0:numplt)
      integer s

      prdcls = 0.0d0
      if (num .eq. 0) return
      do s=1,numspc
        prdcls = prdcls + tabprs(cnt(s),spctot(s)) +                  &
                 tababs(num-cnt(s),spctot(s))
      end do
      prdcls = prdcls - dble(numspc) * tabnum(num)

      return

      end

!********************* crvbll ****************************
! Randomise species lists within clusters, curveball algorithm of
! Strona et al. (2014). Pairs of plots trade species that occur in only one of
! them. The number of species of each plot and the frequency of each species
! in each cluster do not change.

      subroutine crvbll(pa,numplt,numspc,clusid,numcls,numtrd)

      implicit none

      integer numplt,numspc
      integer pa(numspc,numplt)
      integer clusid(numplt)
      integer numcls
!     trades per plot
      integer numtrd

      integer, allocatable :: plt(:),spc(:)
      double precision unifrnd
      integer h,i,j,s,t
      integer a,b
      integer num,numdif,numa

      allocate(plt(numplt),spc(numspc))
      call rndstart()

      do j=1,numcls
        num = 0
        do i=1,numplt
          if (clusid(i) .eq. j) then
            num = num + 1
            plt(num) = i
          endif
        end do
        if (num .lt. 2) cycle

        do t=1,numtrd*num
          a = min(num,int(unifrnd() * num) + 1)
          b = min(num-1,int(unifrnd() * (num-1)) + 1)
          if (b .ge. a) b = b + 1
          a = plt(a)
          b = plt(b)

          numdif = 0
          numa = 0
          do s=1,numspc
            if (pa(s,a) .ne. pa(s,b)) then
              numdif = numdif + 1
              spc(numdif) = s
              numa = numa + pa(s,a)
            endif
          end do

!         a random selection of numa species goes to plot a
          do i=1,numdif
            h = min(numdif,i + int(unifrnd() * (numdif-i+1)))
            s = spc(h)
            spc(h) = spc(i)
            if (i .le. numa) then
              pa(s,a) = 1
              pa(s,b) = 0
            else
              pa(s,a) = 0
              pa(s,b) = 1
            endif
          end do
        end do
      end do

      call rndend()
      deallocate(plt,spc)

      return

      end
