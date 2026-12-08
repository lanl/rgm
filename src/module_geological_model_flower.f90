!
! © 2024-2026. Triad National Security, LLC. All rights reserved.
!
! This program was produced under U.S. Government contract 89233218CNA000001
! for Los Alamos National Laboratory (LANL), which is operated by
! Triad National Security, LLC for the U.S. Department of Energy/National Nuclear
! Security Administration. All rights in the program are reserved by
! Triad National Security, LLC, and the U.S. Department of Energy/National
! Nuclear Security Administration. The Government is granted for itself and
! others acting on its behalf a nonexclusive, paid-up, irrevocable worldwide
! license in this material to reproduce, prepare derivative works,
! distribute copies to the public, perform publicly and display publicly,
! and to permit others to do so.
!
! Author:
!    Kai Gao, kaigao@lanl.gov
!


!
! Flower-like branched fault systems of rgm2_curved and rgm3_curved, called
! flowers here for short: closely aligned listric faults with their bottoms
! chopped out. A flower has a steep master fault and two sets of branches, one
! leaning toward each side. The branches of a set share one listric shape
! (steep at the top, flatter with depth, as the faults of rgm2_curved), so
! they are copies of one curve shifted sideways at a quasi regular spacing.
! Followed downward, each branch ends where it meets the master fault or the
! first branch of the other set (its bottom is chopped out there). The master
! fault bends into the first branch of one set at the split point. Each fault
! shifts its hanging wall along the fault; the displacement decays away from
! the fault, so the blocks tilt toward the faults. A branch shifts only the
! block between itself and the fault that it starts on, and its offset
! reaches its start. Normal faults make a negative flower (a sag), reverse
! faults a positive flower (a pop-up). In a 3D model, a flower is this
! section across the strike, carried along the trace of the master fault in
! map view, and the displacement of a branch can fall to zero along strike.
! The faults are carried as chains of points (meshes in 3D) that move with
! the rocks, and the labels are marked from them at the end, so that they
! keep their width.
!
module geological_model_flower

    use libflit
    use geological_model_utility
    use geological_model_label

    implicit none

    ! Degrees to radians and pi in single precision
    real, parameter :: d2r = real(const_deg2rad)
    real, parameter :: rpi = real(const_pi)

    !
    !> A fault of a flower: its trace x(i) (0-based column at the 0-based row
    !> i - 1 of the padded model), the row where it starts (its bottom, on its
    !> parent), its displacement (positive for a normal fault), the width of
    !> the decay of the displacement away from the fault (0: no decay) and the
    !> side of its hanging wall (+1: toward +x2); the master fault starts
    !> below the model. bound is the fault on the hanging-wall side of a
    !> branch that closes its block at its start (0: none)
    !
    type flower_fault
        real :: zroot = 0.0, disp = 0.0, decay = 0.0, hside = 0.0
        integer :: bound = 0
        logical :: master = .false.
        real, allocatable, dimension(:) :: x
    end type flower_fault

    !
    !> A flower: its faults and the order in which they act
    !
    type flower
        type(flower_fault), allocatable, dimension(:) :: fault
        integer, allocatable, dimension(:) :: order
        ! Column and row of the split point
        real :: xs = 0.0, zs = 0.0
    end type flower

    !
    !> A flower of a 3D model: the flower sec of the section across the strike
    !> (the traces of its faults count from the column sec%xs of the split
    !> point), carried along the trace of the master fault in map view. The
    !> trace passes through the point (c2 along x2, c3 along x3) and strikes at
    !> the angle strike (from x3 toward x2); along it (from u0 on, every grid
    !> point), g is the deviation of the trace across the strike, s a scale of
    !> the section, and a(:, k) the weight of the displacement of the fault k.
    !
    type flower_3d
        type(flower) :: sec
        real :: c2 = 0.0, c3 = 0.0, strike = 0.0, u0 = 0.0
        real, allocatable, dimension(:) :: g, s
        real, allocatable, dimension(:, :) :: a
    end type flower_3d

    !
    !> A fault of a flower of a 3D model, in the map coordinates (u, v) around
    !> the point (c2 along x2, c3 along x3): u runs along the strike (an angle
    !> from x3 toward x2, with its cosine cphi and sine sphi) and v across it.
    !> The fault surface is v = g(u) + s(u)*x(row): x is the trace of the fault
    !> in the section across the strike, g the trace of the master fault in map
    !> view, and s the scale of the section; d(u) is the displacement
    !> (positive for a normal fault). g, s and d are sampled every grid point
    !> from u0 on. The hanging wall is on the side hside of the surface in v.
    !> A branch (yn_block) moves only its block, between its surface and the
    !> surface v = g(u) + s(u)*c(row) of the fault that bounds it, above its
    !> start at the row zr; own(row) is the side of the hanging wall of the
    !> fault that forms the bounding surface at each row. The rocks move in
    !> the section, on paths parallel to the trace, by the displacement times
    !> a Gaussian decay of the width decay away from the surface (0: none); sb
    !> and sc are the arc lengths along the traces (arc_table).
    !
    type flower_surface
        real :: c2 = 0.0, c3 = 0.0, cphi = 1.0, sphi = 0.0, u0 = 0.0
        real, allocatable, dimension(:) :: g, s, d, x, c, own
        real, allocatable, dimension(:, :) :: sb, sc
        real :: decay = 0.0, hside = 1.0, zr = 0.0
        logical :: yn_block = .false.
    end type flower_surface

    private
    public :: flower, flower_fault, flower_3d
    public :: flower_draw_2d
    public :: flower_apply_2d
    public :: flower_draw_3d
    public :: flower_apply_3d

contains

    !
    !> Lean of a listric branch from the vertical at the row z: phi1 at the
    !> model top (row ztm) and above it, growing by dphi over the model
    !> depth m1
    !
    pure function branch_lean(z, phi1, dphi, ztm, m1) result(phi)

        real, intent(in) :: z, phi1, dphi, ztm, m1
        real :: phi

        phi = min(phi1 + dphi*min(max((z - ztm)/m1, 0.0), 1.25), 65.0*d2r)

    end function branch_lean

    !
    !> Trace of a branch from the point (xr, zr) upward, leaning toward the
    !> side (+1: toward +x2) by branch_lean; below zr, the trace keeps its
    !> values
    !
    subroutine branch_trace(x, xr, zr, side, phi1, dphi, ztm, m1)

        real, dimension(:), intent(inout) :: x
        real, intent(in) :: xr, zr, side, phi1, dphi, ztm, m1

        integer :: i, i1, n

        n = size(x)
        i1 = min(max(floor(zr), 0), n - 1) + 1
        x(i1) = xr + side*(zr - (i1 - 1.0))*tan(branch_lean(zr, phi1, dphi, ztm, m1))
        do i = i1 - 1, 1, -1
            x(i) = x(i + 1) + side*tan(branch_lean(i - 0.5, phi1, dphi, ztm, m1))
        end do

    end subroutine branch_trace

    !
    !> Value of a trace x (at the rows 0, 1, ...) at the fractional row z
    !
    pure function row_value(x, z) result(v)

        real, dimension(:), intent(in) :: x
        real, intent(in) :: z
        real :: v

        integer :: i
        real :: w

        i = min(max(int(z), 0), size(x) - 2)
        w = min(max(z - i, 0.0), 1.0)
        v = (1.0 - w)*x(i + 1) + w*x(i + 2)

    end function row_value

    !
    !> Draw nfl flowers in a padded 2D model of n1 rows, with the model top at
    !> the row ne1 and the model columns from ne2 on; m1 and m2 are the model
    !> sizes. The master fault (dip from fdip) rises to the split point (depth
    !> from fz, relative to m1) and bends into the first branch of one set;
    !> the first branch of the other set starts at the split point. A branch
    !> dips by an angle from bdip at the model top, and its dip decreases by
    !> an angle from ddip over the model depth (a listric fault). Each set has
    !> a number of branches from nbr (drawn for each flower), at the horizontal
    !> spacing from spacing (relative to m1, with a jitter of 25%): the
    !> branches outside the first one start on the master fault below the
    !> split point, and those inside it cross above the split point and start
    !> on the first branch of the other set. disp: range of the displacement
    !> ([0, 0] = [0.02, 0.05]*m1); mdisp: range of the displacement of the
    !> master fault relative to it; decay: range of the width of the decay of
    !> the displacement away from each fault (relative to m1). ftype:
    !> 'negative' (normal faults), 'positive' (reverse faults), 'hybrid'
    !> (reverse master fault and first branches, the other branches normal
    !> and smaller) or 'random' (negative or positive).
    !
    function flower_draw_2d(nfl, n1, ne1, ne2, m1, m2, seed, fdip, fz, nbr, bdip, ddip, disp, mdisp, spacing, decay, ftype) result(fl)

        integer, intent(in) :: nfl, n1, ne1, ne2, m1, m2, seed
        integer, dimension(1:2), intent(in) :: nbr
        real, dimension(1:2), intent(in) :: fdip, fz, bdip, ddip, disp, mdisp, spacing, decay
        character(len=*), intent(in) :: ftype
        type(flower), allocatable, dimension(:) :: fl

        type(flower_fault), allocatable, dimension(:) :: ff
        real, allocatable, dimension(:) :: pos
        real, dimension(1:2) :: rdisp, phi1, dphi
        real :: r(1:16), rr(1:6), xs, zs, ztm, sgn, side, sd, mlean, kr, z, q, lam, dec, dx, zn, zi, zo, p1, dp, rm1
        integer :: f, i, j, s, so, nf, ia, nin, is, nins(1:2), nouts(1:2), nb
        integer, allocatable, dimension(:) :: kind
        logical :: yn_done

        allocate (fl(1:nfl))
        if (nfl == 0) then
            return
        end if
        if (maxval(abs(disp)) == 0) then
            rdisp = [0.02, 0.05]*m1
        else
            rdisp = disp
        end if
        ztm = real(ne1)
        rm1 = real(m1)
        ! One flower lies near the center of the model; several flowers spread
        ! evenly across it, with a jitter
        pos = random(nfl, range=[-0.15, 0.15]*m2/nfl, seed=safe_seed(int(seed, 8)*331))
        if (nfl == 1) then
            pos = pos*2.0/3.0
        else
            do f = 1, nfl
                pos(f) = pos(f) + ((f - 0.5)/nfl - 0.5)*m2
            end do
        end if

        do f = 1, nfl

            r = random(16, range=[0.0, 1.0], seed=safe_seed(int(seed, 8)*337 + f))
            nb = min(nbr(1) + int(r(15)*(nbr(2) - nbr(1) + 1)), nbr(2))
            select case (ftype)
                case ('negative')
                    sgn = 1.0
                case ('positive', 'hybrid')
                    sgn = -1.0
                case default
                    sgn = merge(1.0, -1.0, r(1) < 0.5)
            end select
            zs = ne1 + (fz(1) + (fz(2) - fz(1))*r(2))*m1
            xs = ne2 + 0.5*(m2 - 1.0) + pos(f)
            ! The set whose first branch continues the master fault (1: the
            ! branches lean toward -x2, 2: toward +x2)
            is = merge(2, 1, r(3) < 0.5)
            side = merge(1.0, -1.0, is == 2)
            mlean = (90.0 - (fdip(1) + (fdip(2) - fdip(1))*r(4)))*d2r
            ! The listric shape of each set
            do s = 1, 2
                phi1(s) = (90.0 - (bdip(1) + (bdip(2) - bdip(1))*r(4 + s)))*d2r
                dphi(s) = (ddip(1) + (ddip(2) - ddip(1))*r(6 + s))*d2r
            end do
            dec = (decay(1) + (decay(2) - decay(1))*r(9))*m1

            allocate (ff(1:2*max(nb, 1)), kind(1:2*max(nb, 1)))

            ! The master fault: steep below the split point, where it leans
            ! slightly toward the side of its branch (so that its hanging wall
            ! stays on one side), and bending into that branch over 2*kr rows
            kr = 0.03*m1
            ff(1)%master = .true.
            ff(1)%zroot = n1 + 1.0
            ff(1)%disp = sgn*(rdisp(1) + (rdisp(2) - rdisp(1))*r(10))*(mdisp(1) + (mdisp(2) - mdisp(1))*r(16))
            ff(1)%decay = max(dec, 0.4*m1)
            ff(1)%hside = -side
            kind(1) = 0
            allocate (ff(1)%x(1:n1))
            do i = n1, 1, -1
                z = i - 1.0
                if (z >= zs + kr .or. i == n1) then
                    ff(1)%x(i) = xs - side*(z - zs)*tan(mlean)
                else
                    q = min(max((zs + kr - (z + 0.5))/(2.0*kr), 0.0), 1.0)
                    q = q*q*(3.0 - 2.0*q)
                    lam = mlean + (branch_lean(z + 0.5, phi1(is), dphi(is), ztm, rm1) - mlean)*q
                    ff(1)%x(i) = ff(1)%x(i + 1) + side*tan(lam)
                end if
            end do

            ! The first branch of the other set starts at the split point
            so = 3 - is
            ff(2)%x = ff(1)%x
            call branch_trace(ff(2)%x, row_value(ff(1)%x, zs), zs, -side, phi1(so), dphi(so), ztm, rm1)
            ff(2)%zroot = zs
            ff(2)%disp = sgn*(rdisp(1) + (rdisp(2) - rdisp(1))*r(11))
            ff(2)%decay = dec
            ff(2)%hside = side
            ff(2)%bound = 1
            kind(2) = 1
            nf = 2

            ! The other branches of each set: copies of the first branch
            ! shifted sideways. An outer branch starts on the master fault below
            ! the split point; an inner branch crosses above the split point
            ! and starts on the first branch of the other set (fault ia)
            ! Numbers of outer branches (up to two in each set) and of inner
            ! branches (the rest in one set; in the other set up to two, and
            ! none where the first set has more than two, so that the inner
            ! branches of the two sets do not cross in a dense lattice)
            s = merge(1, 2, r(12) < 0.5)
            nouts(s) = min(int(r(13)*3.0), 2, nb - 1)
            nins(s) = nb - 1 - nouts(s)
            nouts(3 - s) = min(int(r(14)*3.0), 2, nb - 1)
            nins(3 - s) = merge(0, min(nb - 1 - nouts(3 - s), 2), nins(s) > 2)
            do s = 1, 2
                sd = merge(1.0, -1.0, s == 2)
                so = 3 - s
                ia = merge(2, 1, s == is)
                nin = nins(s)
                zi = zs
                zo = zs
                do j = 1, nin + nouts(s)
                    rr = random(6, range=[0.0, 1.0], seed=safe_seed(int(seed, 8)*349 + 1000*f + 100*s + j))
                    dx = (spacing(1) + (spacing(2) - spacing(1))*rr(1))*m1*(0.75 + 0.5*rr(2))
                    ! The shape of this branch, close to that of its set
                    p1 = max(phi1(s) + (2.0*rr(3) - 1.0)*d2r, 2.0*d2r)
                    dp = dphi(s) + 2.0*(2.0*rr(4) - 1.0)*d2r
                    yn_done = .false.
                    if (j <= nin) then
                        zn = zi - dx/(tan(branch_lean(zi, phi1(s), dphi(s), ztm, rm1)) &
                            + tan(branch_lean(zi, phi1(so), dphi(so), ztm, rm1)))
                        if (zn >= ztm + 0.3*m1) then
                            zi = zn
                            nf = nf + 1
                            ff(nf)%x = ff(ia)%x
                            call branch_trace(ff(nf)%x, row_value(ff(ia)%x, zn), zn, sd, p1, dp, ztm, rm1)
                            yn_done = .true.
                        end if
                    else
                        zn = zo + dx/tan(branch_lean(zo, phi1(s), dphi(s), ztm, rm1))
                        if (zn <= ztm + 0.95*m1) then
                            zo = zn
                            nf = nf + 1
                            ff(nf)%x = ff(1)%x
                            call branch_trace(ff(nf)%x, row_value(ff(1)%x, zn), zn, sd, p1, dp, ztm, rm1)
                            yn_done = .true.
                        end if
                    end if
                    if (yn_done) then
                        ff(nf)%zroot = zn
                        ff(nf)%disp = sgn*(rdisp(1) + (rdisp(2) - rdisp(1))*rr(5))
                        if (ftype == 'hybrid') then
                            ff(nf)%disp = 0.7*abs(ff(nf)%disp)
                        end if
                        ff(nf)%decay = dec*(0.8 + 0.4*rr(6))
                        ff(nf)%hside = -sd
                        kind(nf) = merge(merge(3, 4, s == is), 2, j <= nin)
                        ! The block of an inner branch closes on its parent; that
                        ! of an outer branch on the master fault, or for the set
                        ! of the second fault, on that fault above the split
                        ! point (its trace follows the master fault below)
                        ff(nf)%bound = merge(ia, merge(1, 2, s == is), j <= nin)
                    end if
                end do
            end do

            ! The order of the faults: the outer branches, from the deepest start
            ! up; then the inner branches that start on the first branch of the
            ! other set, from the lowest start up, and that first branch; then
            ! the inner branches that start on the master fault, and the master
            ! fault. The parents act first (flower_apply_2d, flower_apply_3d):
            ! the master fault, the second fault, then the other branches in
            ! this order
            allocate (fl(f)%order(1:nf))
            j = 0
            do
                i = 0
                do s = 3, nf
                    if (kind(s) == 2) then
                        if (i == 0) then
                            i = s
                        else if (ff(s)%zroot > ff(i)%zroot) then
                            i = s
                        end if
                    end if
                end do
                if (i == 0) then
                    exit
                end if
                j = j + 1
                fl(f)%order(j) = i
                kind(i) = -1
            end do
            do s = 3, nf
                if (kind(s) == 3) then
                    j = j + 1
                    fl(f)%order(j) = s
                end if
            end do
            j = j + 1
            fl(f)%order(j) = 2
            do s = 3, nf
                if (kind(s) == 4) then
                    j = j + 1
                    fl(f)%order(j) = s
                end if
            end do
            fl(f)%order(nf) = 1
            fl(f)%fault = ff(1:nf)
            fl(f)%xs = xs
            fl(f)%zs = zs
            deallocate (ff, kind)

        end do

    end function flower_draw_2d

    !
    !> Apply the flowers to the padded 2D model arrays (velocity w, RGT t,
    !> facies m). The faults act from the parents to their branches: the
    !> master fault first, then the second fault, then the other branches.
    !> The rocks move along a fault, on paths parallel to its trace (at a
    !> constant horizontal distance from it), by its displacement along the
    !> path, so that they follow the bends of the fault. The displacement
    !> decays away from the fault with a Gaussian profile (as with
    !> yn_disp_decay of rgm2_curved). The master fault moves its hanging wall.
    !> A branch moves only its block, between itself and the fault that bounds
    !> it, with its full displacement down to its start on that fault, where
    !> the block closes. Across the block, the paths change from those along
    !> the branch to those along the bounding fault, so that the block slides
    !> along both, and the block takes its rocks from its own side of the
    !> bounding fault only, so that the offset there stays sharp. A reverse
    !> branch lifts its block away from its start, so its displacement grows
    !> from zero there over four times the displacement, and the block
    !> stretches instead of opening a gap; its offset is half a grid point
    !> about one row above the start.
    !>
    !> A block in the footwall of a fault with the same sense (or in the
    !> hanging wall of a fault with the other sense) reduces the offset of
    !> that fault. The displacement of that fault grows by that of the branch,
    !> as the slips of branches add up along the fault they join, so that no
    !> offset cancels.
    !>
    !> The faults are carried as chains of points in pc (labels id0 + 1,
    !> id0 + 2, ...): each fault moves the points of the older faults (those
    !> of the thrusts included) as it moves the rocks, and then adds its own
    !> points, from its start upward. The points of a bounding fault stay,
    !> and their displacement follows the shifts of the blocks along it. The
    !> labels are marked from the chains afterwards (chain_label_2d), so that
    !> they keep their width however the faults are bent or cut.
    !
    subroutine flower_apply_2d(fl, id0, w, t, m, pc, yn_facies)

        type(flower), dimension(:), intent(in) :: fl
        integer, intent(in) :: id0
        real, dimension(:, :), intent(inout) :: w, t
        real, allocatable, dimension(:, :), intent(inout) :: m
        type(fault_chain), intent(inout) :: pc
        logical, intent(in) :: yn_facies

        real, allocatable, dimension(:, :) :: ww, tt, mm
        real, allocatable, dimension(:) :: b, c, sb, sc, alpha, qx, qz, qd, dd
        integer, allocatable, dimension(:) :: qid, qch, ord, edge
        logical, allocatable, dimension(:) :: yn_bound
        real :: x0, dsp, dec, hs, zs, xs, zp, xp, zn, xn, zq, xq, z1, zr, g, q
        integer :: n1, n2, fi, nf, k, kb, ko, io, i, j, l, id, ni, nj, it, nq
        logical :: yn_block
        ! Spacing of the points along a fault (rows)
        real, parameter :: dp = 0.5

        n1 = size(w, 1)
        n2 = size(w, 2)
        id = id0
        allocate (b(1:n1), c(1:n1), sb(1:n1), sc(1:n1), alpha(1:n1), edge(1:n1))
        call chain_append(pc, [real ::], [real ::], [real ::], [integer ::], [integer ::])

        do fi = 1, size(fl)

            nf = size(fl(fi)%fault)
            ! Parents act before their branches: the master fault, then the
            ! second fault, then the other branches in their order
            ord = [1, 2, pack(fl(fi)%order, fl(fi)%order > 2)]

            ! The displacements. The bounding trace of a block follows its
            ! bounding fault above the start of that fault, and the fault that
            ! it starts on below. Where the block reduces the offset of one of
            ! these faults, the displacement of that fault grows by that of the
            ! branch. The branches come before their parents here, so that the
            ! growth passes on toward the master fault
            dd = fl(fi)%fault%disp
            do io = nf, 2, -1
                k = ord(io)
                ko = fl(fi)%fault(k)%bound
                do while (ko > 0)
                    if (fl(fi)%fault(k)%hside*fl(fi)%fault(ko)%hside*dd(k)*dd(ko) > 0) then
                        dd(ko) = dd(ko) + sign(abs(dd(k)), dd(ko))
                    end if
                    if (fl(fi)%fault(k)%zroot <= fl(fi)%fault(ko)%zroot) then
                        exit
                    end if
                    ko = fl(fi)%fault(ko)%bound
                end do
            end do

            do io = 1, nf

                k = ord(io)
                b = fl(fi)%fault(k)%x
                dsp = dd(k)
                dec = fl(fi)%fault(k)%decay
                hs = fl(fi)%fault(k)%hside
                zr = fl(fi)%fault(k)%zroot
                kb = fl(fi)%fault(k)%bound
                ! A branch moves its block, between itself and its bounding
                ! fault kb (trace c), above its start
                yn_block = kb > 0

                ! The weight of the displacement: one, except at the start of a
                ! branch. A block of a normal branch moves with its full
                ! displacement down to its start. A block of a reverse branch
                ! rises away from its start, and its displacement grows from zero
                ! there over four times the displacement (as 1 - (1 - s)**2), so
                ! that the block stretches at most twofold instead of opening a
                ! gap at its start; the offset is half a grid point about one row
                ! above the start
                do i = 1, n1
                    alpha(i) = 1.0
                    if (yn_block) then
                        q = zr - (i - 1.0)
                        if (q <= 0) then
                            alpha(i) = 0.0
                        else if (dsp < 0) then
                            q = min(q/(4.0*abs(dsp)), 1.0)
                            alpha(i) = 1.0 - (1.0 - q)**2
                        end if
                    end if
                end do

                ! Arc length along the trace from the top row
                sb(1) = 0.0
                do i = 2, n1
                    sb(i) = sb(i - 1) + sqrt(1.0 + (b(i) - b(i - 1))**2)
                end do

                if (yn_block) then
                    c = fl(fi)%fault(kb)%x
                    sc(1) = 0.0
                    do i = 2, n1
                        sc(i) = sc(i - 1) + sqrt(1.0 + (c(i) - c(i - 1))**2)
                    end do
                    ! The block lies on the side -hs of the bounding trace; edge
                    ! is the last column on that side at each row. A grid point
                    ! on the trace belongs to the hanging wall of the fault that
                    ! made the offset there
                    do i = 1, n1
                        ko = kb
                        do while (i - 1.0 >= fl(fi)%fault(ko)%zroot .and. fl(fi)%fault(ko)%bound > 0)
                            ko = fl(fi)%fault(ko)%bound
                        end do
                        if (hs > 0) then
                            edge(i) = merge(floor(c(i)), ceiling(c(i)) - 1, fl(fi)%fault(ko)%hside < 0)
                        else
                            edge(i) = merge(ceiling(c(i)), floor(c(i)) + 1, fl(fi)%fault(ko)%hside > 0)
                        end if
                    end do
                    ! The faults that form the bounding trace
                    yn_bound = [(.false., i = 1, nf)]
                    ko = kb
                    do while (ko > 0)
                        yn_bound(ko) = .true.
                        ko = fl(fi)%fault(ko)%bound
                    end do
                end if

                ! Move the hanging wall (the block of a branch): each point takes
                ! the values of its source point, up the fault from it for a
                ! normal fault
                ww = w
                tt = t
                if (yn_facies) then
                    mm = m
                end if
                !$omp parallel do private(i, j, x0, zq, xq, ni, nj) collapse(2)
                do j = 1, n2
                    do i = 1, n1
                        x0 = j - 1.0
                        if ((x0 - b(i))*hs < 0) then
                            cycle
                        end if
                        if (yn_block) then
                            if (i - 1.0 >= zr .or. (edge(i) - x0)*hs < 0) then
                                cycle
                            end if
                        end if
                        call source_point(i - 1.0, x0, zq, xq)
                        ni = min(max(nint(zq) + 1, 1), n1)
                        nj = min(max(nint(xq) + 1, 1), n2)
                        if (yn_block) then
                            w(i, j) = bilinear_side(ww, zq, xq, edge, hs)
                            t(i, j) = bilinear_side(tt, zq, xq, edge, hs)
                            nj = side_column(nj, edge(ni), hs, n2)
                        else
                            w(i, j) = bilinear(ww, zq, xq)
                            t(i, j) = bilinear(tt, zq, xq)
                        end if
                        if (yn_facies) then
                            m(i, j) = mm(ni, nj)
                        end if
                    end do
                end do
                !$omp end parallel do

                ! Move the points of the older faults with the rocks
                !$omp parallel do private(l, zs, xs, zp, xp, zn, xn, zq, xq, it, ko, g)
                do l = 1, pc%n
                    zs = pc%z(l)
                    xs = pc%x(l)
                    if (yn_block) then
                        ! The points of the bounding faults stay: the block slides
                        ! along them. The displacement of the fault that made the
                        ! offset on the trace grows by the shift of the block in
                        ! its hanging wall, and shrinks by that in its footwall
                        ko = pc%id(l) - id
                        if (ko >= 1 .and. ko <= nf) then
                            if (yn_bound(ko)) then
                                if (zs < zr .and. abs(row_value(c, zs) - xs) < 0.01) then
                                    g = row_value(alpha, zs)
                                    if (dec > 0) then
                                        g = g*exp(-0.5*((xs - row_value(b, zs))/dec)**2)
                                    end if
                                    pc%disp(l) = pc%disp(l) - hs*fl(fi)%fault(ko)%hside*dsp*g
                                end if
                                cycle
                            end if
                        end if
                        ! Only the rocks on the side of the block move into it. The
                        ! point that the shift took from the source s is now at p
                        ! with source(p) = s (a fixed-point iteration), if p lies
                        ! in the block
                        if ((row_value(c, zs) - xs)*hs < 0) then
                            cycle
                        end if
                        zp = zs
                        xp = xs
                        do it = 1, 40
                            call source_point(zp, xp, zq, xq)
                            zn = zp + zs - zq
                            xn = xp + xs - xq
                            if (abs(zn - zp) + abs(xn - xp) < 1.0e-3) then
                                zp = zn
                                xp = xn
                                exit
                            end if
                            zp = zn
                            xp = xn
                        end do
                        if (zp >= zr .or. (xp - row_value(b, zp))*hs < 0 .or. (row_value(c, zp) - xp)*hs < 0) then
                            cycle
                        end if
                    else
                        ! A point of the hanging wall moves along its path by the
                        ! displacement there
                        if ((xs - row_value(b, zs))*hs < 0) then
                            cycle
                        end if
                        g = dsp
                        if (dec > 0) then
                            g = g*exp(-0.5*((xs - row_value(b, zs))/dec)**2)
                        end if
                        zp = arc_row(sb, arc_at(sb, zs) + g)
                        xp = row_value(b, zp) + xs - row_value(b, zs)
                    end if
                    pc%z(l) = zp
                    pc%x(l) = xp
                end do
                !$omp end parallel do

                ! The points of this fault, from just above its start upward
                z1 = merge(zr - 0.5*dp, n1 - 1.0, yn_block)
                nq = max(floor(z1/dp), 0) + 1
                allocate (qx(1:nq), qz(1:nq), qd(1:nq), qid(1:nq), qch(1:nq))
                do i = 1, nq
                    qz(i) = z1 - (i - 1)*dp
                    qx(i) = row_value(b, qz(i))
                    qd(i) = dsp*row_value(alpha, qz(i))
                end do
                qid = id + k
                qch = 1
                call chain_append(pc, qx, qz, qd, qid, qch)
                deallocate (qx, qz, qd, qid, qch)

            end do
            id = id + nf
        end do

    contains

        !
        !> The source (zq, xq) of the point (z, x) (0-based) in the hanging wall
        !> (the block) of the current fault: the point up the path through it,
        !> parallel to the trace, by the displacement times its decay. Across a
        !> block, the source changes from that on the path along the branch
        !> (at the branch) to that on the path along the bounding fault (at
        !> that fault)
        !
        subroutine source_point(z, x, zq, xq)

            real, intent(in) :: z, x
            real, intent(out) :: zq, xq

            real :: s, bz, cz, zc, wb

            bz = row_value(b, z)
            s = dsp*row_value(alpha, z)
            if (dec > 0) then
                s = s*exp(-0.5*((x - bz)/dec)**2)
            end if
            zq = arc_row(sb, arc_at(sb, z) - s)
            xq = row_value(b, zq) + x - bz
            if (yn_block) then
                cz = row_value(c, z)
                zc = arc_row(sc, arc_at(sc, z) - s)
                wb = 1.0
                if (abs(cz - bz) > 1.0e-3) then
                    wb = min(max((cz - x)/(cz - bz), 0.0), 1.0)
                end if
                xq = wb*xq + (1.0 - wb)*(row_value(c, zc) + x - cz)
                zq = wb*zq + (1.0 - wb)*zc
            end if

        end subroutine source_point

        !
        !> The arc length s along a trace at the 0-based row z, beyond the
        !> trace continued vertically
        !
        pure function arc_at(s, z) result(v)

            real, dimension(:), intent(in) :: s
            real, intent(in) :: z
            real :: v

            if (z <= 0) then
                v = s(1) + z
            else if (z >= size(s) - 1.0) then
                v = s(size(s)) + z - (size(s) - 1.0)
            else
                v = row_value(s, z)
            end if

        end function arc_at

        !
        !> The 0-based row where the arc length s along a trace is v (the
        !> inverse of arc_at)
        !
        pure function arc_row(s, v) result(z)

            real, dimension(:), intent(in) :: s
            real, intent(in) :: v
            real :: z

            integer :: lo, hi, mid, n

            n = size(s)
            if (v <= s(1)) then
                z = v - s(1)
            else if (v >= s(n)) then
                z = n - 1.0 + v - s(n)
            else
                lo = 1
                hi = n
                do while (hi - lo > 1)
                    mid = (lo + hi)/2
                    if (s(mid) <= v) then
                        lo = mid
                    else
                        hi = mid
                    end if
                end do
                z = lo - 1.0 + (v - s(lo))/(s(hi) - s(lo))
            end if

        end function arc_row

        pure function bilinear(a, z, x) result(val)

            real, dimension(:, :), intent(in) :: a
            real, intent(in) :: z, x
            real :: val

            integer :: i1, j1, na, nb2
            real :: wz, wx, zc, xc

            na = size(a, 1)
            nb2 = size(a, 2)
            zc = min(max(z, 0.0), na - 1.001)
            xc = min(max(x, 0.0), nb2 - 1.001)
            i1 = int(zc) + 1
            j1 = int(xc) + 1
            wz = zc - (i1 - 1)
            wx = xc - (j1 - 1)
            val = a(i1, j1)*(1 - wz)*(1 - wx) + a(i1 + 1, j1)*wz*(1 - wx) &
                + a(i1, j1 + 1)*(1 - wz)*wx + a(i1 + 1, j1 + 1)*wz*wx

        end function bilinear

        !
        !> The column jj (1-based) moved onto the side -hs of a bounding
        !> trace, whose last column on that side is e (0-based), within 1 to n
        !
        pure function side_column(jj, e, hs, n) result(js)

            integer, intent(in) :: jj, e, n
            real, intent(in) :: hs
            integer :: js

            if (hs > 0) then
                js = min(jj, e + 1)
            else
                js = max(jj, e + 1)
            end if
            js = min(max(js, 1), n)

        end function side_column

        !
        !> Bilinear interpolation of a at the 0-based point (z, x) from one side
        !> of a bounding trace only (the side -hs, whose last column at each
        !> row is edge): a column of the stencil beyond the last column takes
        !> the value at the last column
        !
        pure function bilinear_side(a, z, x, edge, hs) result(val)

            real, dimension(:, :), intent(in) :: a
            real, intent(in) :: z, x, hs
            integer, dimension(:), intent(in) :: edge
            real :: val

            integer :: i1, j1, na, nb2
            real :: wz, wx, zc, xc

            na = size(a, 1)
            nb2 = size(a, 2)
            zc = min(max(z, 0.0), na - 1.001)
            xc = min(max(x, 0.0), nb2 - 1.001)
            i1 = int(zc) + 1
            j1 = int(xc) + 1
            wz = zc - (i1 - 1)
            wx = xc - (j1 - 1)
            val = a(i1, side_column(j1, edge(i1), hs, nb2))*(1 - wz)*(1 - wx) &
                + a(i1 + 1, side_column(j1, edge(i1 + 1), hs, nb2))*wz*(1 - wx) &
                + a(i1, side_column(j1 + 1, edge(i1), hs, nb2))*(1 - wz)*wx &
                + a(i1 + 1, side_column(j1 + 1, edge(i1 + 1), hs, nb2))*wz*wx

        end function bilinear_side

    end subroutine flower_apply_2d

    !
    !> Draw nfl flowers in a padded 3D model (n2 by n3 columns; the model of
    !> m1 by m2 by m3 starts at the row ne1 and the columns ne2 and ne3). Each
    !> flower is a flower of flower_draw_2d in the section across its strike,
    !> carried along the trace of its master fault. fstrike: range of the
    !> strike of the master fault (degrees, from x3 toward x2); dstrike: range
    !> of the largest deviation of the local strike along the trace (degrees);
    !> radius: range of the half length along strike over which the
    !> displacement of a branch falls to zero (relative to (m2 + m3)/2), so a
    !> branch can die out along strike; the master fault and the two first
    !> branches run through. The section also widens and narrows along strike
    !> by up to 25%. The flowers spread evenly across the mean strike.
    !
    function flower_draw_3d(nfl, n1, n2, n3, ne1, ne2, ne3, m1, m2, m3, seed, fdip, fz, nbr, bdip, ddip, disp, mdisp, &
            spacing, decay, ftype, fstrike, dstrike, radius) result(fl3)

        integer, intent(in) :: nfl, n1, n2, n3, ne1, ne2, ne3, m1, m2, m3, seed
        integer, dimension(1:2), intent(in) :: nbr
        real, dimension(1:2), intent(in) :: fdip, fz, bdip, ddip, disp, mdisp, spacing, decay, fstrike, dstrike, radius
        character(len=*), intent(in) :: ftype
        type(flower_3d), allocatable, dimension(:) :: fl3

        type(flower), allocatable, dimension(:) :: fl
        type(fractal_noise_1d) :: sn
        real, allocatable, dimension(:) :: dphi
        real :: r(1:4), rr(1:2), mw, off, cphi, sphi, umin, umax, tp, uc, ul, u
        integer :: f, j, k, nu, nk, iu

        allocate (fl3(1:nfl))
        if (nfl == 0) then
            return
        end if
        mw = 0.5*(m2 + m3)
        fl = flower_draw_2d(nfl, n1, ne1, 0, m1, nint(mw), seed, fdip, fz, nbr, bdip, ddip, disp, mdisp, spacing, decay, ftype)

        do f = 1, nfl

            r = random(4, range=[0.0, 1.0], seed=safe_seed(int(seed, 8)*353 + f))
            fl3(f)%sec = fl(f)
            fl3(f)%strike = (fstrike(1) + (fstrike(2) - fstrike(1))*r(1))*d2r
            cphi = cos(fl3(f)%strike)
            sphi = sin(fl3(f)%strike)
            ! The split point lies off the model center across the strike
            off = fl(f)%xs - 0.5*(nint(mw) - 1.0)
            fl3(f)%c3 = ne3 + 0.5*(m3 - 1.0) - off*sphi
            fl3(f)%c2 = ne2 + 0.5*(m2 - 1.0) + off*cphi

            ! The along-strike axis covers the padded model
            umin = float_huge
            umax = -float_huge
            do k = 1, 2
                do j = 1, 2
                    tp = ((k - 1)*(n3 - 1.0) - fl3(f)%c3)*cphi + ((j - 1)*(n2 - 1.0) - fl3(f)%c2)*sphi
                    umin = min(umin, tp)
                    umax = max(umax, tp)
                end do
            end do
            nu = ceiling(umax - umin) + 2
            fl3(f)%u0 = umin

            ! The trace of the master fault: a smooth deviation of the strike
            sn%n1 = nu
            sn%octaves = 2
            sn%periods1 = 1
            sn%seed = safe_seed(int(seed, 8)*359 + f)
            dphi = sn%generate()
            dphi = dphi/maxval(abs(dphi))*(dstrike(1) + (dstrike(2) - dstrike(1))*r(2))*d2r
            fl3(f)%g = cumsum(tan(dphi))
            fl3(f)%g = fl3(f)%g - fl3(f)%g(min(max(nint(-umin) + 1, 1), nu))

            ! The section widens and narrows along strike
            sn%seed = safe_seed(int(seed, 8)*367 + f)
            dphi = sn%generate()
            fl3(f)%s = 1.0 + 0.25*dphi/maxval(abs(dphi))

            ! The displacement of each branch along strike: an elliptical patch
            nk = size(fl(f)%fault)
            allocate (fl3(f)%a(1:nu, 1:nk))
            fl3(f)%a = 1.0
            do k = 3, nk
                rr = random(2, range=[0.0, 1.0], seed=safe_seed(int(seed, 8)*373 + 100*f + k))
                uc = (0.6*rr(1) - 0.3)*mw
                ul = (radius(1) + (radius(2) - radius(1))*rr(2))*mw
                do iu = 1, nu
                    u = umin + (iu - 1.0)
                    fl3(f)%a(iu, k) = max(0.0, 1.0 - ((u - uc)/ul)**2)
                end do
            end do

        end do

    end function flower_draw_3d

    !
    !> Apply the flowers to the padded 3D model arrays (velocity w, RGT t,
    !> facies m), as flower_apply_2d in each section across the strike (at
    !> each u): the faults act from the parents to their branches, the rocks
    !> move along a fault on paths parallel to its trace in the section, and a
    !> branch moves only its block, between itself and the fault that bounds
    !> it, with its displacement down to its start. The displacement of a
    !> fault grows by that of the branches whose blocks would reduce its
    !> offset, at each u, since the displacement of a branch falls to zero
    !> along strike (flower_draw_3d). The faults are carried as meshes of
    !> points in pm (labels id0 + 1, id0 + 2, ...): each fault moves the
    !> meshes of the older faults (those of the thrusts included) as it moves
    !> the rocks, and then adds its own mesh. The points of a bounding fault
    !> stay, and their displacement follows the shifts of the blocks along
    !> it. The labels are marked from the meshes afterwards (mesh_label_3d).
    !
    subroutine flower_apply_3d(fl3, id0, w, t, m, pm, yn_facies)

        type(flower_3d), dimension(:), intent(in) :: fl3
        integer, intent(in) :: id0
        real, dimension(:, :, :), intent(inout) :: w, t
        real, allocatable, dimension(:, :, :), intent(inout) :: m
        type(fault_mesh), intent(inout) :: pm
        logical, intent(in) :: yn_facies

        type(flower_surface) :: sf
        real, allocatable, dimension(:, :) :: dd
        real, allocatable, dimension(:) :: hs
        integer, allocatable, dimension(:) :: ord
        logical, allocatable, dimension(:) :: yn_bound
        integer :: n1, nf, nu, fi, io, k, ko, kb, i, id

        n1 = size(w, 1)
        id = id0
        allocate (sf%own(1:n1))

        do fi = 1, size(fl3)

            nf = size(fl3(fi)%sec%fault)
            nu = size(fl3(fi)%g)
            hs = fl3(fi)%sec%fault%hside
            ! Parents act before their branches: the master fault, then the
            ! second fault, then the other branches in their order
            ord = [1, 2, pack(fl3(fi)%sec%order, fl3(fi)%sec%order > 2)]

            ! The displacements along strike, grown as in flower_apply_2d, at
            ! each sample of u
            allocate (dd(1:nu, 1:nf))
            do k = 1, nf
                dd(:, k) = fl3(fi)%sec%fault(k)%disp*fl3(fi)%a(:, k)
            end do
            do io = nf, 2, -1
                k = ord(io)
                ko = fl3(fi)%sec%fault(k)%bound
                do while (ko > 0)
                    where (hs(k)*hs(ko)*dd(:, k)*dd(:, ko) > 0)
                        dd(:, ko) = dd(:, ko) + sign(abs(dd(:, k)), dd(:, ko))
                    end where
                    if (fl3(fi)%sec%fault(k)%zroot <= fl3(fi)%sec%fault(ko)%zroot) then
                        exit
                    end if
                    ko = fl3(fi)%sec%fault(ko)%bound
                end do
            end do

            sf%c2 = fl3(fi)%c2
            sf%c3 = fl3(fi)%c3
            sf%cphi = cos(fl3(fi)%strike)
            sf%sphi = sin(fl3(fi)%strike)
            sf%u0 = fl3(fi)%u0
            sf%g = fl3(fi)%g
            sf%s = fl3(fi)%s

            do io = 1, nf

                k = ord(io)
                kb = fl3(fi)%sec%fault(k)%bound
                sf%x = fl3(fi)%sec%fault(k)%x - fl3(fi)%sec%xs
                sf%d = dd(:, k)
                sf%decay = fl3(fi)%sec%fault(k)%decay
                sf%hside = hs(k)
                sf%zr = fl3(fi)%sec%fault(k)%zroot
                sf%yn_block = kb > 0
                call arc_table(sf%x, sf%s, sf%sb)

                yn_bound = [(.false., i = 1, nf)]
                if (sf%yn_block) then
                    sf%c = fl3(fi)%sec%fault(kb)%x - fl3(fi)%sec%xs
                    call arc_table(sf%c, sf%s, sf%sc)
                    ! A grid point on the bounding surface belongs to the hanging
                    ! wall of the fault that made the offset there
                    do i = 1, n1
                        ko = kb
                        do while (i - 1.0 >= fl3(fi)%sec%fault(ko)%zroot .and. fl3(fi)%sec%fault(ko)%bound > 0)
                            ko = fl3(fi)%sec%fault(ko)%bound
                        end do
                        sf%own(i) = hs(ko)
                    end do
                    ! The faults that form the bounding surface
                    ko = kb
                    do while (ko > 0)
                        yn_bound(ko) = .true.
                        ko = fl3(fi)%sec%fault(ko)%bound
                    end do
                end if

                call surface_shift_3d(sf, w, t, m, pm, yn_facies, id, yn_bound, hs)
                call surface_mesh_3d(sf, pm, id + k, size(w, 2), size(w, 3))

            end do
            id = id + nf
            deallocate (dd)

        end do

    end subroutine flower_apply_3d

    !
    !> The arc length sa(row, iu) along the trace v = g + s(iu)*x(row) of a
    !> surface in the section at the sample iu of u, from the top row down
    !
    pure subroutine arc_table(x, s, sa)

        real, dimension(:), intent(in) :: x, s
        real, allocatable, dimension(:, :), intent(out) :: sa

        integer :: i, iu

        allocate (sa(1:size(x), 1:size(s)))
        do iu = 1, size(s)
            sa(1, iu) = 0.0
            do i = 2, size(x)
                sa(i, iu) = sa(i - 1, iu) + sqrt(1.0 + (s(iu)*(x(i) - x(i - 1)))**2)
            end do
        end do

    end subroutine arc_table

    !
    !> The arc length along a trace (sa of arc_table) at the 0-based row z,
    !> between the samples iu and iu + 1 of u (wu: weight of the second);
    !> beyond the trace, continued vertically
    !
    pure function surface_arc(sa, iu, wu, z) result(v)

        real, dimension(:, :), intent(in) :: sa
        integer, intent(in) :: iu
        real, intent(in) :: wu, z
        real :: v

        integer :: i, n
        real :: w

        n = size(sa, 1)
        if (z <= 0) then
            v = z
        else if (z >= n - 1.0) then
            v = (1.0 - wu)*sa(n, iu) + wu*sa(n, iu + 1) + z - (n - 1.0)
        else
            i = int(z)
            w = z - i
            v = (1.0 - wu)*((1.0 - w)*sa(i + 1, iu) + w*sa(i + 2, iu)) &
                + wu*((1.0 - w)*sa(i + 1, iu + 1) + w*sa(i + 2, iu + 1))
        end if

    end function surface_arc

    !
    !> The 0-based row where the arc length along a trace is v (the inverse of
    !> surface_arc)
    !
    pure function surface_arc_row(sa, iu, wu, v) result(z)

        real, dimension(:, :), intent(in) :: sa
        integer, intent(in) :: iu
        real, intent(in) :: wu, v
        real :: z

        integer :: lo, hi, mid, n
        real :: slo, shi

        n = size(sa, 1)
        shi = (1.0 - wu)*sa(n, iu) + wu*sa(n, iu + 1)
        if (v <= 0) then
            z = v
        else if (v >= shi) then
            z = n - 1.0 + v - shi
        else
            lo = 1
            hi = n
            do while (hi - lo > 1)
                mid = (lo + hi)/2
                if ((1.0 - wu)*sa(mid, iu) + wu*sa(mid, iu + 1) <= v) then
                    lo = mid
                else
                    hi = mid
                end if
            end do
            slo = (1.0 - wu)*sa(lo, iu) + wu*sa(lo, iu + 1)
            shi = (1.0 - wu)*sa(hi, iu) + wu*sa(hi, iu + 1)
            z = lo - 1.0 + (v - slo)/(shi - slo)
        end if

    end function surface_arc_row

    !
    !> The map coordinates (u, v) of the point (y along x2, x along x3) for
    !> the surface sf, the sample iu of u before it and the weight wu of the
    !> next one, and there the trace g, the scale s of the section and the
    !> displacement d
    !
    pure subroutine surface_frame(sf, y, x, u, v, iu, wu, g, s, d)

        type(flower_surface), intent(in) :: sf
        real, intent(in) :: y, x
        real, intent(out) :: u, v, wu, g, s, d
        integer, intent(out) :: iu

        real :: uq

        u = (x - sf%c3)*sf%cphi + (y - sf%c2)*sf%sphi
        v = -(x - sf%c3)*sf%sphi + (y - sf%c2)*sf%cphi
        uq = u - sf%u0
        iu = min(max(floor(uq) + 1, 1), size(sf%g) - 1)
        wu = min(max(uq - (iu - 1.0), 0.0), 1.0)
        g = (1.0 - wu)*sf%g(iu) + wu*sf%g(iu + 1)
        s = (1.0 - wu)*sf%s(iu) + wu*sf%s(iu + 1)
        d = (1.0 - wu)*sf%d(iu) + wu*sf%d(iu + 1)

    end subroutine surface_frame

    !
    !> The weight of the displacement d of the surface sf at the 0-based row
    !> z: one, except for a block, whose weight is zero from its start down,
    !> and for a reverse block grows from zero at its start over four times
    !> the displacement (as in flower_apply_2d)
    !
    pure function surface_weight(sf, z, d) result(a)

        type(flower_surface), intent(in) :: sf
        real, intent(in) :: z, d
        real :: a

        integer :: i
        real :: w, q0, q1

        a = 1.0
        if (sf%yn_block) then
            i = min(max(int(z), 0), size(sf%x) - 2)
            w = min(max(z - i, 0.0), 1.0)
            q0 = sf%zr - i
            q1 = sf%zr - (i + 1.0)
            if (d < 0) then
                q0 = min(q0/(4.0*abs(d)), 1.0)
                q1 = min(q1/(4.0*abs(d)), 1.0)
                a = merge(1.0 - (1.0 - q0)**2, 0.0, q0 > 0)*(1.0 - w) + merge(1.0 - (1.0 - q1)**2, 0.0, q1 > 0)*w
            else
                a = merge(1.0, 0.0, q0 > 0)*(1.0 - w) + merge(1.0, 0.0, q1 > 0)*w
            end if
        end if

    end function surface_weight

    !
    !> The decay of the displacement of the surface sf at the distance dv
    !> across the strike from its trace at the 0-based row z (sample iu of u)
    !
    pure function surface_decay(sf, iu, z, dv) result(a)

        type(flower_surface), intent(in) :: sf
        integer, intent(in) :: iu
        real, intent(in) :: z, dv
        real :: a

        real :: q

        a = 1.0
        if (sf%decay > 0) then
            ! The distance from the trace normal to it in map view
            q = sf%g(iu + 1) - sf%g(iu) + (sf%s(iu + 1) - sf%s(iu))*row_value(sf%x, z)
            a = exp(-0.5*(dv/(sqrt(1.0 + q**2)*sf%decay))**2)
        end if

    end function surface_decay

    !
    !> The source (zq, vq), in the same section, of the point (z, v) in the
    !> hanging wall (the block) of the surface sf, as source_point of
    !> flower_apply_2d: up the path through the point, parallel to the trace
    !> in the section, by the displacement times its weight and decay; across
    !> a block, the source changes from that on the path along the surface
    !> to that on the path along the bounding surface. iu, wu, g, s and d are
    !> those of surface_frame at the point.
    !
    pure subroutine surface_source(sf, iu, wu, g, s, d, z, v, zq, vq)

        type(flower_surface), intent(in) :: sf
        integer, intent(in) :: iu
        real, intent(in) :: wu, g, s, d, z, v
        real, intent(out) :: zq, vq

        real :: bz, cz, zc, sd, wb

        bz = g + s*row_value(sf%x, z)
        sd = d*surface_weight(sf, z, d)*surface_decay(sf, iu, z, v - bz)
        zq = surface_arc_row(sf%sb, iu, wu, surface_arc(sf%sb, iu, wu, z) - sd)
        vq = g + s*row_value(sf%x, zq) + v - bz
        if (sf%yn_block) then
            cz = g + s*row_value(sf%c, z)
            zc = surface_arc_row(sf%sc, iu, wu, surface_arc(sf%sc, iu, wu, z) - sd)
            wb = 1.0
            if (abs(cz - bz) > 1.0e-3) then
                wb = min(max((cz - v)/(cz - bz), 0.0), 1.0)
            end if
            vq = wb*vq + (1.0 - wb)*(g + s*row_value(sf%c, zc) + v - cz)
            zq = wb*zq + (1.0 - wb)*zc
        end if

    end subroutine surface_source

    !
    !> Whether the grid point (i, j, k) (1-based) lies on the side of the
    !> block of the surface sf (the side -hside of its bounding surface); a
    !> point on the bounding surface belongs to the hanging wall of the
    !> fault that made the offset there
    !
    pure function block_side(sf, i, j, k) result(yn)

        type(flower_surface), intent(in) :: sf
        integer, intent(in) :: i, j, k
        logical :: yn

        integer :: iu
        real :: u, v, wu, g, s, d, e

        call surface_frame(sf, j - 1.0, k - 1.0, u, v, iu, wu, g, s, d)
        e = (g + s*sf%c(i) - v)*sf%hside
        yn = e > 0 .or. (e == 0 .and. sf%own(i)*sf%hside < 0)

    end function block_side

    !
    !> Shift the hanging wall of the surface sf (the block of a branch) in the
    !> padded 3D model arrays (velocity w, RGT t, facies m): each grid point
    !> of it takes the values of its source point; a block takes them from
    !> its own side of the bounding surface only. Then move the meshes pm
    !> with the rocks: a point stays where it is if it lies outside the
    !> hanging wall (the block), and it appears at the point p of the
    !> hanging wall (the block) whose source it is, if there is one. The points
    !> of the bounding faults (yn_bound, by fault of the flower, whose labels
    !> start after id) stay, and their displacement grows by the shift of
    !> the block where it lies in their hanging wall (hs: sides of the
    !> hanging walls), and shrinks by it where it lies in their footwall.
    !
    subroutine surface_shift_3d(sf, w, t, m, pm, yn_facies, id, yn_bound, hs)

        type(flower_surface), intent(in) :: sf
        real, dimension(:, :, :), intent(inout) :: w, t
        real, allocatable, dimension(:, :, :), intent(inout) :: m
        type(fault_mesh), intent(inout) :: pm
        logical, intent(in) :: yn_facies
        integer, intent(in) :: id
        logical, dimension(:), intent(in) :: yn_bound
        real, dimension(:), intent(in) :: hs

        real, allocatable, dimension(:, :, :) :: ww, tt, mm
        real, allocatable, dimension(:) :: t2, t3, tz
        integer, allocatable, dimension(:) :: kp
        logical, allocatable, dimension(:) :: stay, move
        integer :: n1, n2, n3, i, j, k, l, it, np, iu, ko, mi
        real :: z, u, v, wu, g, s, d, bz, cz, zq, vq, yq, xq, zs, vs, zp, vp, zn, vn, a

        n1 = size(w, 1)
        n2 = size(w, 2)
        n3 = size(w, 3)
        ww = w
        tt = t
        if (yn_facies) then
            mm = m
        end if
        !$omp parallel do private(i, j, k, z, u, v, iu, wu, g, s, d, bz, cz, zq, vq, yq, xq) collapse(3)
        do k = 1, n3
            do j = 1, n2
                do i = 1, n1
                    z = i - 1.0
                    call surface_frame(sf, j - 1.0, k - 1.0, u, v, iu, wu, g, s, d)
                    bz = g + s*sf%x(i)
                    if ((v - bz)*sf%hside < 0) then
                        cycle
                    end if
                    if (sf%yn_block) then
                        if (z >= sf%zr) then
                            cycle
                        end if
                        if (.not. block_side(sf, i, j, k)) then
                            cycle
                        end if
                    end if
                    call surface_source(sf, iu, wu, g, s, d, z, v, zq, vq)
                    if (abs(zq - z) + abs(vq - v) < 1.0e-4) then
                        cycle
                    end if
                    yq = sf%c2 + u*sf%sphi + vq*sf%cphi
                    xq = sf%c3 + u*sf%cphi - vq*sf%sphi
                    if (sf%yn_block) then
                        call sample_side(zq, yq, xq, w(i, j, k), t(i, j, k), m, i, j, k)
                    else
                        w(i, j, k) = trilinear(ww, zq, yq, xq)
                        t(i, j, k) = trilinear(tt, zq, yq, xq)
                        if (yn_facies) then
                            m(i, j, k) = mm(min(max(nint(zq) + 1, 1), n1), min(max(nint(yq) + 1, 1), n2), &
                                min(max(nint(xq) + 1, 1), n3))
                        end if
                    end if
                end do
            end do
        end do
        !$omp end parallel do

        np = pm%n
        if (np == 0) then
            return
        end if
        allocate (t2(1:np), t3(1:np), tz(1:np), stay(1:np), move(1:np), kp(1:np))
        ! The fault of the flower that each point belongs to (or none)
        do mi = 1, pm%nm
            kp(pm%off(mi) + 1:pm%off(mi) + pm%ns(mi)*pm%nu(mi)) = pm%id(mi) - id
        end do
        !$omp parallel do private(l, it, ko, z, u, v, iu, wu, g, s, d, bz, cz, zq, vq, zs, vs, zp, vp, zn, vn, a)
        do l = 1, np
            t2(l) = pm%x2(l)
            t3(l) = pm%x3(l)
            tz(l) = pm%z(l)
            stay(l) = .true.
            move(l) = .false.
            if (.not. pm%v(l)) then
                stay(l) = .false.
                cycle
            end if
            zs = pm%z(l)
            call surface_frame(sf, pm%x2(l), pm%x3(l), u, vs, iu, wu, g, s, d)
            bz = g + s*row_value(sf%x, zs)
            if (sf%yn_block) then
                cz = g + s*row_value(sf%c, zs)
                ko = kp(l)
                if (ko >= 1 .and. ko <= size(yn_bound)) then
                    if (yn_bound(ko)) then
                        if (zs < sf%zr .and. abs(cz - vs) < 0.01) then
                            a = surface_weight(sf, zs, d)*surface_decay(sf, iu, zs, vs - bz)
                            pm%disp(l) = pm%disp(l) - sf%hside*hs(ko)*d*a
                        end if
                        cycle
                    end if
                end if
                stay(l) = .not. (zs < sf%zr .and. (vs - bz)*sf%hside >= 0 .and. (cz - vs)*sf%hside >= 0)
                if ((cz - vs)*sf%hside < 0) then
                    cycle
                end if
                ! The point p of the block with source(p) = s (a fixed-point
                ! iteration), if there is one
                zp = zs
                vp = vs
                do it = 1, 40
                    call surface_source(sf, iu, wu, g, s, d, zp, vp, zq, vq)
                    zn = zp + zs - zq
                    vn = vp + vs - vq
                    if (abs(zn - zp) + abs(vn - vp) < 1.0e-3) then
                        zp = zn
                        vp = vn
                        exit
                    end if
                    zp = zn
                    vp = vn
                end do
                if (zp >= sf%zr .or. (vp - g - s*row_value(sf%x, zp))*sf%hside < 0 &
                        .or. (g + s*row_value(sf%c, zp) - vp)*sf%hside < 0) then
                    cycle
                end if
            else
                ! A point of the hanging wall moves along its path by the
                ! displacement there
                if ((vs - bz)*sf%hside < 0) then
                    cycle
                end if
                stay(l) = .false.
                a = d*surface_decay(sf, iu, zs, vs - bz)
                zp = surface_arc_row(sf%sb, iu, wu, surface_arc(sf%sb, iu, wu, zs) + a)
                vp = g + s*row_value(sf%x, zp) + vs - bz
            end if
            move(l) = .true.
            tz(l) = zp
            t2(l) = sf%c2 + u*sf%sphi + vp*sf%cphi
            t3(l) = sf%c3 + u*sf%cphi - vp*sf%sphi
        end do
        !$omp end parallel do
        call mesh_split_3d(pm, t2, t3, tz, stay, move)

    contains

        !
        !> The values of w, t and m at the point (z, y, x) (0-based) of the
        !> arrays before the shift, from the grid points on the side of the
        !> block only: trilinear interpolation over those of the eight grid
        !> points around it (all of them if none is on that side); the facies
        !> is that of the closest of them
        !
        subroutine sample_side(z, y, x, wv, tv, mv, i0, j0, k0)

            real, intent(in) :: z, y, x
            real, intent(inout) :: wv, tv
            real, allocatable, dimension(:, :, :), intent(inout) :: mv
            integer, intent(in) :: i0, j0, k0

            integer :: i1, j1, k1, a1, a2, a3, ib, jb, kb
            real :: wz, wy, wx, zc, yc, xc, c, sw, best
            logical :: yn_any

            zc = min(max(z, 0.0), n1 - 1.001)
            yc = min(max(y, 0.0), n2 - 1.001)
            xc = min(max(x, 0.0), n3 - 1.001)
            i1 = int(zc) + 1
            j1 = int(yc) + 1
            k1 = int(xc) + 1
            wz = zc - (i1 - 1)
            wy = yc - (j1 - 1)
            wx = xc - (k1 - 1)
            yn_any = .false.
            do a3 = 0, 1
                do a2 = 0, 1
                    do a1 = 0, 1
                        if (block_side(sf, i1 + a1, j1 + a2, k1 + a3)) then
                            yn_any = .true.
                        end if
                    end do
                end do
            end do
            wv = 0.0
            tv = 0.0
            sw = 0.0
            best = -1.0
            ib = i1
            jb = j1
            kb = k1
            do a3 = 0, 1
                do a2 = 0, 1
                    do a1 = 0, 1
                        if (yn_any) then
                            if (.not. block_side(sf, i1 + a1, j1 + a2, k1 + a3)) then
                                cycle
                            end if
                        end if
                        c = merge(wz, 1.0 - wz, a1 == 1)*merge(wy, 1.0 - wy, a2 == 1)*merge(wx, 1.0 - wx, a3 == 1)
                        wv = wv + c*ww(i1 + a1, j1 + a2, k1 + a3)
                        tv = tv + c*tt(i1 + a1, j1 + a2, k1 + a3)
                        sw = sw + c
                        if (c > best) then
                            best = c
                            ib = i1 + a1
                            jb = j1 + a2
                            kb = k1 + a3
                        end if
                    end do
                end do
            end do
            if (sw > 0) then
                wv = wv/sw
                tv = tv/sw
            else
                wv = ww(ib, jb, kb)
                tv = tt(ib, jb, kb)
            end if
            if (yn_facies) then
                mv(i0, j0, k0) = mm(ib, jb, kb)
            end if

        end subroutine sample_side

        pure function trilinear(a, z, y, x) result(val)

            real, dimension(:, :, :), intent(in) :: a
            real, intent(in) :: z, y, x
            real :: val

            integer :: i1, j1, k1
            real :: wz, wy, wx, zc, yc, xc

            zc = min(max(z, 0.0), size(a, 1) - 1.001)
            yc = min(max(y, 0.0), size(a, 2) - 1.001)
            xc = min(max(x, 0.0), size(a, 3) - 1.001)
            i1 = int(zc) + 1
            j1 = int(yc) + 1
            k1 = int(xc) + 1
            wz = zc - (i1 - 1)
            wy = yc - (j1 - 1)
            wx = xc - (k1 - 1)
            val = a(i1, j1, k1)*(1 - wz)*(1 - wy)*(1 - wx) + a(i1 + 1, j1, k1)*wz*(1 - wy)*(1 - wx) &
                + a(i1, j1 + 1, k1)*(1 - wz)*wy*(1 - wx) + a(i1, j1, k1 + 1)*(1 - wz)*(1 - wy)*wx &
                + a(i1 + 1, j1 + 1, k1)*wz*wy*(1 - wx) + a(i1 + 1, j1, k1 + 1)*wz*(1 - wy)*wx &
                + a(i1, j1 + 1, k1 + 1)*(1 - wz)*wy*wx + a(i1 + 1, j1 + 1, k1 + 1)*wz*wy*wx

        end function trilinear

    end subroutine surface_shift_3d

    !
    !> Add to the meshes pm the mesh of the fault sf with the label id: a
    !> section at each sample of u, with a point at each row, within the padded
    !> model of n2 by n3 columns. A point is valid above the start of a branch
    !> where the displacement is at least half a grid point (the fault causes
    !> no visible offset beyond).
    !
    subroutine surface_mesh_3d(sf, pm, id, n2, n3)

        type(flower_surface), intent(in) :: sf
        type(fault_mesh), intent(inout) :: pm
        integer, intent(in) :: id, n2, n3

        real, allocatable, dimension(:) :: q2, q3, qz, qd
        logical, allocatable, dimension(:) :: qv
        integer :: n1, nu, iu, i, j
        real :: u, v, du, a

        n1 = size(sf%x)
        nu = size(sf%g)
        allocate (q2(1:nu*n1), q3(1:nu*n1), qz(1:nu*n1), qd(1:nu*n1), qv(1:nu*n1))

        !$omp parallel do private(iu, i, j, u, v, a)
        do iu = 1, nu
            u = sf%u0 + (iu - 1.0)
            do i = 1, n1
                j = (iu - 1)*n1 + i
                v = sf%g(iu) + sf%s(iu)*sf%x(i)
                q3(j) = sf%c3 + u*sf%cphi - v*sf%sphi
                q2(j) = sf%c2 + u*sf%sphi + v*sf%cphi
                qz(j) = i - 1.0
                a = surface_weight(sf, i - 1.0, sf%d(iu))
                qv(j) = a > 0 .and. abs(sf%d(iu)) >= 0.5 .and. q2(j) >= -2.0 .and. q2(j) <= n2 + 1.0 &
                    .and. q3(j) >= -2.0 .and. q3(j) <= n3 + 1.0
                ! The displacement of the hanging wall, positive for a normal fault
                qd(j) = sf%d(iu)*a
            end do
        end do
        !$omp end parallel do

        ! The points of a section are one row apart: farther apart along a
        ! gently dipping part of the surface
        du = 1.0
        do i = 1, n1 - 1
            du = max(du, sqrt(1.0 + (maxval(abs(sf%s))*(sf%x(i + 1) - sf%x(i)))**2))
        end do
        call mesh_append(pm, q2, q3, qz, qd, qv, nu, n1, id, 0.5*rpi, 0.0, du, 1.0)

    end subroutine surface_mesh_3d

end module geological_model_flower
