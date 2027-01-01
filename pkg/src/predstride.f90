! Partitions for a series of cluster numbers that optimise the leave-one-out
! prediction of species lists, and random data to compare them with.
! Written for vegsoup.
!
! The score is that of subroutine optpred. Its logarithms depend only on the
! number of plots with (or without) a species in the cluster and in the data
! set, and on the shrinkage. As many partitions have to be evaluated they are
! tabulated once by subroutine prdtab, for the frequencies that occur in the
! data. All species must occur at least once.
!
! The tables are large. prdpth and prdovl are called by functions in
! prdcall.c, as .Fortran would copy all arguments in each call.
!
!********************* prdtab ****************************
! contributions of the plots of a cluster to the score
! tabprs(g,c,t)	c plots with a species that occurs in frq(t) plots
! tababs(g,c,t)	c plots without a species that occurs in frq(t) plots
! tabnum(g,m)	common denominator, cluster of m plots
! g is the index of the shrinkage, see optpred

      subroutine prdtab(numplt,numgrd,grid,numfrq,frq,tabprs,tababs,  &
                        tabnum)

      implicit none

      integer numplt,numgrd,numfrq
      double precision grid(numgrd)
      integer frq(numfrq)
      double precision tabprs(numgrd,0:numplt,numfrq)
      double precision tababs(numgrd,0:numplt,numfrq)
      double precision tabnum(numgrd,0:numplt)
      double precision rel
      integer c,t,g

      tabprs = 0.0d0
      tababs = 0.0d0
      tabnum = 0.0d0

      do t=1,numfrq
        rel = (dble(frq(t)) - 0.5d0) / dble(numplt)
        do c=1,frq(t)
          do g=1,numgrd
            tabprs(g,c,t) = dble(c) * log(dble(c-1) + grid(g) * rel)
          end do
        end do
        rel = 1.0d0 - (dble(frq(t)) + 0.5d0) / dble(numplt)
        do c=1,numplt-frq(t)
          do g=1,numgrd
            tababs(g,c,t) = dble(c) * log(dble(c-1) + grid(g) * rel)
          end do
        end do
      end do
      do c=1,numplt
        do g=1,numgrd
          tabnum(g,c) = dble(c) * log(dble(c-1) + grid(g))
        end do
      end do

      return

      end

!********************* prdovl ****************************
! number of species shared by pairs of plots, and their Bray-Curtis
! dissimilarities, lower triangle by columns

      subroutine prdovl(pa,numplt,numspc,ovl,dis)

      implicit none

      integer numplt,numspc
      integer pa(numspc,numplt)
      integer ovl(numplt,numplt)
      double precision dis(*)

      integer, parameter :: i8 = selected_int_kind(18)
!     species lists as bits, 62 species in each integer
      integer(i8), allocatable :: bits(:,:)
      integer i,j,s,w,h
      integer numwrd

      numwrd = (numspc - 1) / 62 + 1
      allocate(bits(numwrd,numplt))
      bits = 0
      do i=1,numplt
        do s=1,numspc
          w = (s - 1) / 62 + 1
          if (pa(s,i) .ne. 0) bits(w,i) = ibset(bits(w,i),mod(s-1,62))
        end do
      end do

      do i=1,numplt
        do j=i,numplt
          h = 0
          do w=1,numwrd
            h = h + popcnt(iand(bits(w,i),bits(w,j)))
          end do
          ovl(j,i) = h
          ovl(i,j) = h
        end do
      end do

      h = 0
      do i=1,numplt-1
        do j=i+1,numplt
          h = h + 1
          dis(h) = 1.0d0 - 2.0d0 * dble(ovl(j,i)) /                   &
                   dble(max(ovl(i,i) + ovl(j,j),1))
        end do
      end do

      deallocate(bits)

      return

      end

!********************* prdpth ****************************
! optimised partitions for numbers of clusters mincls to maxcls
!
! Each partition is the best one of several starts: the partition given in
! start, the optimised partition of one cluster less with the most profitable
! cluster split and, if back is not 0, the optimised partition of one cluster
! more with the most profitable pair of clusters merged.
!
! Changes of the score by moving a plot are sums over the species of that plot,
! once the changes for a plot without any species are known for each cluster.

      subroutine prdpth(pa,numplt,numspc,mincls,maxcls,start,back,    &
                        numgrd,numfrq,tabprs,tababs,tabnum,spcfrq,    &
                        ovl,clusid,score)

      implicit none

      integer numplt,numspc
      integer mincls,maxcls
      integer pa(numspc,numplt)
      integer start(numplt,mincls:maxcls)
      integer back
      integer numgrd,numfrq
      double precision tabprs(numgrd,0:numplt,numfrq)
      double precision tababs(numgrd,0:numplt,numfrq)
      double precision tabnum(numgrd,0:numplt)
!     index of the frequency of each species in the tables
      integer spcfrq(numspc)
!     species shared by pairs of plots
      integer ovl(numplt,numplt)
!     clusid may hold a further start for mincls, 0 if there is none
      integer clusid(numplt,mincls:maxcls)
      double precision score(mincls:maxcls)

!     species are sorted by frequency
      integer, allocatable :: pos(:),frq(:)
!     species lists and their lengths
      integer, allocatable :: lst(:,:),numlst(:)
      integer, allocatable :: cnt(:,:),clssiz(:)
      integer, allocatable :: cur(:),try(:),bst(:)
!     scores of clusters for each shrinkage, tables for the shrinkage in use
      double precision, allocatable :: clsscr(:,:)
      double precision, allocatable :: curprs(:,:),curabs(:,:),curnum(:)
!     change of the score of a cluster by one more or one less plot,
!     without any species (addcls, remcls) and for each species of it
      double precision, allocatable :: addcls(:),remcls(:)
      double precision, allocatable :: addspc(:,:),remspc(:,:)
!     these changes for all plots, valid if stamp equals state of the cluster
      double precision, allocatable :: change(:,:)
      integer, allocatable :: stamp(:,:),state(:)
      integer, allocatable :: hlfcnt(:,:)
      double precision, allocatable :: hlfscr(:,:),allscr(:)
      double precision scr
      integer shr,curshr,clock
      integer k,i,s,h

      allocate(pos(numspc),frq(numspc),lst(numspc,numplt),numlst(numplt))
      allocate(cnt(numspc,maxcls),clssiz(maxcls))
      allocate(cur(numplt),try(numplt),bst(numplt))
      allocate(clsscr(numgrd,maxcls),curnum(0:numplt))
      allocate(curprs(0:numplt,numfrq),curabs(0:numplt,numfrq))
      allocate(addcls(maxcls),remcls(maxcls))
      allocate(addspc(numspc,maxcls),remspc(numspc,maxcls))
      allocate(change(maxcls,numplt),stamp(maxcls,numplt),state(maxcls))
      allocate(hlfcnt(numspc,2),hlfscr(numgrd,2),allscr(numgrd))

      h = 0
      do i=1,numfrq
        do s=1,numspc
          if (spcfrq(s) .ne. i) cycle
          h = h + 1
          pos(h) = s
          frq(h) = i
        end do
      end do
      numlst = 0
      do i=1,numplt
        do s=1,numspc
          if (pa(pos(s),i) .eq. 0) cycle
          numlst(i) = numlst(i) + 1
          lst(numlst(i),i) = s
        end do
      end do

      curshr = 0
      clock = 0
      score = -huge(1.0d0)
      cur = clusid(:,mincls)
      if (minval(cur) .gt. 0) then
        call setcls(mincls)
        call improv(mincls)
      endif
      do k=mincls,maxcls
        cur = start(:,k)
        call setcls(k)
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

      deallocate(pos,frq,lst,numlst,cnt,clssiz,cur,try,bst,clsscr)
      deallocate(curnum,curprs,curabs,addcls,remcls,addspc,remspc)
      deallocate(change,stamp,state,hlfcnt,hlfscr,allscr)

      return

      contains

!     scores of a cluster for all values of shrinkage
      subroutine clsall(c,m,r)
      integer c(numspc),m
      double precision r(numgrd)
      integer s
      r = 0.0d0
      if (m .eq. 0) return
      do s=1,numspc
        r = r + tabprs(:,c(s),frq(s)) +                               &
                tababs(:,m-c(s),frq(s))
      end do
      r = r - dble(numspc) * tabnum(:,m)
      end subroutine clsall

!     count species and plots of the clusters of cur
      subroutine setcls(k)
      integer k,i,j,h
      cnt(:,1:k) = 0
      clssiz(1:k) = 0
      do i=1,numplt
        j = cur(i)
        do h=1,numlst(i)
          cnt(lst(h,i),j) = cnt(lst(h,i),j) + 1
        end do
        clssiz(j) = clssiz(j) + 1
      end do
      do j=1,k
        call clsall(cnt(1,j),clssiz(j),clsscr(1,j))
      end do
      end subroutine setcls

!     choose the shrinkage
      subroutine choose(k)
      integer k,g
      double precision total
      scr = -huge(1.0d0)
      do g=1,numgrd
        total = sum(clsscr(g,1:k))
        if (total .gt. scr) then
          scr = total
          shr = g
        endif
      end do
      if (shr .ne. curshr) then
        curprs = tabprs(shr,:,:)
        curabs = tababs(shr,:,:)
        curnum = tabnum(shr,:)
        curshr = shr
      endif
      end subroutine choose

!     change of the score of cluster j by one plot more or less
      subroutine chgcls(j)
      integer j,s,c,a,t,m
      double precision d,da,b0,b1
      m = clssiz(j)
      b0 = 0.0d0
      b1 = 0.0d0
      do s=1,numspc
        c = cnt(s,j)
        a = m - c
        t = frq(s)
        d = curabs(a,t)
        da = 0.0d0
        if (a .lt. numplt) da = curabs(a+1,t) - d
        b0 = b0 + da
        addspc(s,j) = -da
        if (c .lt. numplt) addspc(s,j) = curprs(c+1,t) - curprs(c,t) - da
        da = 0.0d0
        if (a .gt. 0) da = curabs(a-1,t) - d
        b1 = b1 + da
        remspc(s,j) = -da
        if (c .gt. 0) remspc(s,j) = curprs(c-1,t) - curprs(c,t) - da
      end do
      addcls(j) = b0
      if (m .lt. numplt) addcls(j) = b0 -                             &
                    dble(numspc) * (curnum(m+1) - curnum(m))
      remcls(j) = b1
      if (m .gt. 0) remcls(j) = b1 -                                  &
                    dble(numspc) * (curnum(m-1) - curnum(m))
      clock = clock + 1
      state(j) = clock
      end subroutine chgcls

!     optimise cur as subroutine optpred does, keep it if it is the best,
!     clusters have to be counted before
      subroutine improv(k)
      integer k
      double precision, parameter :: eps = 1.0d-9
      double precision best,r
      integer i,j,h,itr,f,t,nummve,old
      logical dirty(k)
      call choose(k)
      do j=1,k
        call chgcls(j)
      end do
      stamp(1:k,:) = 0
      dirty = .false.
      do itr=1,100
        nummve = 0
        do i=1,numplt
          f = cur(i)
          t = f
          best = eps
!         calculate changes again only for clusters that changed
          if (stamp(f,i) .ne. state(f)) then
            r = remcls(f)
            do h=1,numlst(i)
              r = r + remspc(lst(h,i),f)
            end do
            change(f,i) = r
            stamp(f,i) = state(f)
          endif
          r = change(f,i)
          do j=1,k
            if (j .eq. f) cycle
            if (stamp(j,i) .ne. state(j)) then
              change(j,i) = addcls(j)
              do h=1,numlst(i)
                change(j,i) = change(j,i) + addspc(lst(h,i),j)
              end do
              stamp(j,i) = state(j)
            endif
            if (r + change(j,i) .gt. best) then
              best = r + change(j,i)
              t = j
            endif
          end do
          if (t .ne. f) then
            do h=1,numlst(i)
              cnt(lst(h,i),f) = cnt(lst(h,i),f) - 1
              cnt(lst(h,i),t) = cnt(lst(h,i),t) + 1
            end do
            clssiz(f) = clssiz(f) - 1
            clssiz(t) = clssiz(t) + 1
            cur(i) = t
            call chgcls(f)
            call chgcls(t)
            dirty(f) = .true.
            dirty(t) = .true.
            nummve = nummve + 1
          endif
        end do
        if (nummve .eq. 0) exit
        do j=1,k
          if (dirty(j)) call clsall(cnt(1,j),clssiz(j),clsscr(1,j))
        end do
        dirty = .false.
        old = shr
        call choose(k)
        if (shr .ne. old) then
          do j=1,k
            call chgcls(j)
          end do
        endif
      end do
      if (scr .gt. score(k) + 1.0d-7) then
        score(k) = scr
        clusid(:,k) = cur
      endif
      end subroutine improv

!     start from k - 1 clusters, split the one that gives the best score,
!     only the two halves have to be evaluated
      subroutine split(k)
      integer k,j,i,h
      double precision b,v
      cur = clusid(:,k-1)
      call setcls(k-1)
      allscr = 0.0d0
      do j=1,k-1
        allscr = allscr + clsscr(:,j)
      end do
      b = -huge(1.0d0)
      do j=1,k-1
        try = cur
        call halve(j,k)
        hlfcnt(:,2) = 0
        h = 0
        do i=1,numplt
          if (try(i) .ne. k) cycle
          h = h + 1
          hlfcnt(lst(1:numlst(i),i),2) = hlfcnt(lst(1:numlst(i),i),2) + 1
        end do
        hlfcnt(:,1) = cnt(:,j) - hlfcnt(:,2)
        call clsall(hlfcnt(1,1),clssiz(j)-h,hlfscr(1,1))
        call clsall(hlfcnt(1,2),h,hlfscr(1,2))
        v = maxval(allscr - clsscr(:,j) + hlfscr(:,1) + hlfscr(:,2))
        if (v .gt. b) then
          b = v
          bst = try
        endif
      end do
      cur = bst
      call setcls(k)
      call improv(k)
      end subroutine split

!     the two most dissimilar plots (Bray-Curtis) of cluster j are seeds,
!     others join the more similar one
      subroutine halve(j,new)
      integer j,new,u,v,a,b,n,x,y
      integer mem(numplt)
      double precision d,dmax
      n = 0
      do u=1,numplt
        if (try(u) .ne. j) cycle
        n = n + 1
        mem(n) = u
      end do
      if (n .lt. 2) return
      dmax = -1.0d0
      do x=1,n-1
        u = mem(x)
        do y=x+1,n
          v = mem(y)
          d = braycu(u,v)
          if (d .gt. dmax) then
            dmax = d
            a = u
            b = v
          endif
        end do
      end do
      do x=1,n
        u = mem(x)
        if (u .eq. a .or. u .eq. b) cycle
        if (braycu(u,b) .lt. braycu(u,a)) try(u) = new
      end do
      try(b) = new
      end subroutine halve

      double precision function braycu(u,v)
      integer u,v,n
      n = numlst(u) + numlst(v)
      braycu = 0.0d0
      if (n .gt. 0) braycu = 1.0d0 - 2.0d0 * dble(ovl(v,u)) / dble(n)
      end function braycu

!     start from k + 1 clusters, merge the pair that gives the best score
      subroutine merge(k)
      integer k,u,v,s,t,a,to,from,m
      double precision d,b
      cur = clusid(:,k+1)
      call setcls(k+1)
      call choose(k+1)
      b = -huge(1.0d0)
      to = 1
      from = 2
      do u=1,k
        do v=u+1,k+1
          m = clssiz(u) + clssiz(v)
          d = -dble(numspc) * curnum(m)
          if (m .eq. 0) d = 0.0d0
          do s=1,numspc
            a = cnt(s,u) + cnt(s,v)
            t = frq(s)
            d = d + curprs(a,t) + curabs(m-a,t)
          end do
          d = d - clsscr(shr,u) - clsscr(shr,v)
          if (d .gt. b) then
            b = d
            to = u
            from = v
          endif
        end do
      end do
      where (cur .eq. from) cur = to
      where (cur .gt. from) cur = cur - 1
      call setcls(k)
      call improv(k)
      end subroutine merge

      end

!********************* crvbll ****************************
! Randomise species lists within clusters, curveball algorithm of
! Strona et al. (2014). Pairs of plots trade species that occur in only one of
! them. The number of species of each plot and the frequency of each species
! in each cluster do not change. Species lists are held as bits, see prdovl.

      subroutine crvbll(pa,numplt,numspc,clusid,numcls,numtrd)

      implicit none

      integer numplt,numspc
      integer pa(numspc,numplt)
      integer clusid(numplt)
      integer numcls
!     trades per plot
      integer numtrd

      integer, parameter :: i8 = selected_int_kind(18)
      integer(i8), allocatable :: bits(:,:)
      integer(i8) dif
      integer, allocatable :: plt(:),spc(:)
      double precision unifrnd
      integer h,i,j,s,t,w
      integer a,b
      integer num,numdif,numa,numwrd

      numwrd = (numspc - 1) / 62 + 1
      allocate(plt(numplt),spc(numspc),bits(numwrd,numplt))
      bits = 0
      do i=1,numplt
        do s=1,numspc
          w = (s - 1) / 62 + 1
          if (pa(s,i) .ne. 0) bits(w,i) = ibset(bits(w,i),mod(s-1,62))
        end do
      end do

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
          do w=1,numwrd
            dif = ieor(bits(w,a),bits(w,b))
            numa = numa + popcnt(iand(dif,bits(w,a)))
!           plot b gets all of them for now
            bits(w,a) = iand(bits(w,a),not(dif))
            bits(w,b) = ior(bits(w,b),dif)
            do while (dif .ne. 0)
              numdif = numdif + 1
              spc(numdif) = (w - 1) * 62 + trailz(dif) + 1
              dif = iand(dif,dif-1)
            end do
          end do

!         a random selection of numa species goes to plot a
          do i=1,numdif
            h = min(numdif,i + int(unifrnd() * (numdif-i+1)))
            s = spc(h)
            spc(h) = spc(i)
            if (i .gt. numa) cycle
            w = (s - 1) / 62 + 1
            bits(w,a) = ibset(bits(w,a),mod(s-1,62))
            bits(w,b) = ibclr(bits(w,b),mod(s-1,62))
          end do
        end do
      end do

      call rndend()

      do i=1,numplt
        do s=1,numspc
          pa(s,i) = 0
          if (btest(bits((s-1)/62+1,i),mod(s-1,62))) pa(s,i) = 1
        end do
      end do

      deallocate(plt,spc,bits)

      return

      end
