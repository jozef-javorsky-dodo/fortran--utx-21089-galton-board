module config_mod
    implicit none
    type :: config_t
        integer(8) :: balls = 1000000
        character(len=256) :: out_file = "galton_board_fortran.png"
        integer :: workers = 4
        integer :: width = 1920
        integer :: height = 1080
        integer :: levels = 100
        real(8) :: peg_radius = 2.0d0
        real(8) :: ball_radius = 1.5d0
        real(8) :: peg_spacing_x = 18.0d0
        real(8) :: peg_spacing_y = 15.0d0
        real(8) :: gravity = 981.0d0
        real(8) :: restitution = 0.6d0
        real(8) :: fuzz = 10.0d0
        real(8) :: dt = 0.005d0
    end type config_t
end module config_mod

module simulation_mod
    use config_mod
    implicit none
contains
    function simulate_ball(cfg) result(bin)
        type(config_t), intent(in) :: cfg
        integer :: bin
        real(8) :: x, y, vx, vy, r, dx, dy, dist_sq, min_dist, min_dist_sq
        real(8) :: max_y, half_dt_sq_gravity, peg_x, peg_y, offset, d, nx, ny, dot, overlap
        integer :: row, col

        ! Initial position with small noise
        call random_number(r)
        x = real(cfg%width, 8) / 2.0d0 + (r - 0.5d0) * 0.1d0
        y = 0.0d0
        vx = 0.0d0
        vy = 0.0d0

        max_y = real(cfg%levels, 8) * cfg%peg_spacing_y
        min_dist = cfg%peg_radius + cfg%ball_radius
        min_dist_sq = min_dist * min_dist
        half_dt_sq_gravity = 0.5d0 * cfg%gravity * cfg%dt * cfg%dt

        do while (y < max_y)
            x = x + vx * cfg%dt
            y = y + vy * cfg%dt + half_dt_sq_gravity
            vy = vy + cfg%gravity * cfg%dt

            if (x < 0.0d0) then
                x = 0.0d0
                vx = -vx * cfg%restitution
            else if (x > real(cfg%width - 1, 8)) then
                x = real(cfg%width - 1, 8)
                vx = -vx * cfg%restitution
            end if

            row = nint(y / cfg%peg_spacing_y)
            if (row >= 0 .and. row < cfg%levels) then
                peg_y = real(row, 8) * cfg%peg_spacing_y
                if (mod(row, 2) /= 0) then
                    offset = cfg%peg_spacing_x / 2.0d0
                else
                    offset = 0.0d0
                end if

                col = nint((x - offset) / cfg%peg_spacing_x)
                peg_x = real(col, 8) * cfg%peg_spacing_x + offset

                dx = x - peg_x
                dy = y - peg_y
                dist_sq = dx * dx + dy * dy

                if (dist_sq < min_dist_sq .and. dist_sq > 0.0001d0) then
                    d = sqrt(dist_sq)
                    nx = dx / d
                    ny = dy / d

                    overlap = min_dist - d
                    x = x + nx * overlap
                    y = y + ny * overlap

                    dot = vx * nx + vy * ny
                    if (dot < 0.0d0) then
                        vx = (vx - 2.0d0 * dot * nx) * cfg%restitution
                        vy = (vy - 2.0d0 * dot * ny) * cfg%restitution
                        call random_number(r)
                        vx = vx + (r - 0.5d0) * cfg%fuzz
                        call random_number(r)
                        vy = vy + (r - 0.5d0) * cfg%fuzz
                    end if
                end if
            end if
        end do

        bin = nint(x)
        if (bin < 0) bin = 0
        if (bin >= cfg%width) bin = cfg%width - 1
    end function simulate_ball
end module simulation_mod

program galton_fortran
    use config_mod
    use simulation_mod
    implicit none

    type(config_t) :: cfg
    integer(8), allocatable :: dist(:)
    integer(1), allocatable :: img_data(:)
    integer(8) :: i, max_count, ball_idx
    integer :: x, y, bin, y_bottom, py, idx
    real(8) :: t, t2, r_val, g_val, b_val, inv_max_count
    integer :: r, g, b, bh
    integer, allocatable :: bar_heights(:)
    real(8) :: start_time, end_time
    character(len=256) :: arg

    cfg%out_file = "galton_board_fortran.bmp"

    ! Simple argument parsing (only --balls for demo)
    do i = 1, command_argument_count()
        call get_command_argument(int(i), arg)
        if (trim(arg) == "--balls" .and. i < command_argument_count()) then
            call get_command_argument(int(i+1), arg)
            read(arg, *) cfg%balls
        end if
    end do

    allocate(dist(0:cfg%width-1))
    dist = 0

    call cpu_time(start_time)

    !$omp parallel do private(ball_idx, bin) reduction(+:dist)
    do ball_idx = 1, cfg%balls
        bin = simulate_ball(cfg)
        dist(bin) = dist(bin) + 1
    end do
    !$omp end parallel do

    call cpu_time(end_time)

    ! Rendering Part
    max_count = maxval(dist)
    if (max_count == 0) then
        print *, "No balls simulated."
        stop
    end if

    inv_max_count = 1.0d0 / real(max_count, 8)
    allocate(bar_heights(0:cfg%width-1))
    do x = 0, cfg%width-1
        bar_heights(x) = nint(real(dist(x), 8) * inv_max_count * real(cfg%height, 8))
        if (bar_heights(x) > cfg%height) bar_heights(x) = cfg%height
    end do

    allocate(img_data(cfg%width * cfg%height * 4))
    
    do py = 0, cfg%height - 1
        y_bottom = cfg%height - 1 - py
        t = real(y_bottom, 8) / real(cfg%height, 8)
        
        if (t < 0.5d0) then
            t2 = t * 2.0d0
            r = int(10.0d0 + (220.0d0 - 10.0d0) * t2)
            g = int(10.0d0 + (20.0d0 - 10.0d0) * t2)
            b = int(40.0d0 + (60.0d0 - 40.0d0) * t2)
        else
            t2 = t * 2.0d0 - 1.0d0
            r = int(220.0d0 + (255.0d0 - 220.0d0) * t2)
            g = int(20.0d0 + (215.0d0 - 20.0d0) * t2)
            b = int(60.0d0 + (0.0d0 - 60.0d0) * t2)
        end if

        do x = 0, cfg%width - 1
            idx = (py * cfg%width + x) * 4 + 1
            if (y_bottom < bar_heights(x)) then
                img_data(idx) = r
                img_data(idx+1) = g
                img_data(idx+2) = b
                img_data(idx+3) = 255
            else
                img_data(idx) = 10
                img_data(idx+1) = 10
                img_data(idx+2) = 15
                img_data(idx+3) = 255
            end if
        end do
    end do

    call write_bmp(trim(cfg%out_file), cfg%width, cfg%height, img_data)

    print "(A, F10.3, A, A)", "Completed in ", (end_time - start_time), " seconds. Saved to ", trim(cfg%out_file)

    deallocate(dist, bar_heights, img_data)

contains

    subroutine write_bmp(filename, width, height, data)
        character(len=*), intent(in) :: filename
        integer, intent(in) :: width, height
        integer(1), intent(in) :: data(width*height*4)
        integer(4) :: file_size, offset, header_size, planes_bpp, compression, image_size, res_x, res_y, colors, imp_colors
        integer :: unit, x, y, idx
        integer(1) :: bmp_signature(2)

        file_size = 54 + width * height * 3
        offset = 54
        header_size = 40
        ! Planes (2 bytes) = 1, BPP (2 bytes) = 24. Joined as 0x00180001 (little endian)
        ! Wait, I'll write them separately.
        compression = 0
        image_size = width * height * 3
        res_x = 0
        res_y = 0
        colors = 0
        imp_colors = 0

        open(newunit=unit, file=filename, status='replace', access='stream', form='unformatted')
        
        ! File Header (14 bytes)
        write(unit) "BM"
        write(unit) file_size
        write(unit) 0 ! Reserved
        write(unit) offset

        ! DIB Header (40 bytes)
        write(unit) header_size
        write(unit) width
        write(unit) height
        write(unit) int(1, 2) ! Planes
        write(unit) int(24, 2) ! BPP
        write(unit) compression
        write(unit) image_size
        write(unit) res_x
        write(unit) res_y
        write(unit) colors
        write(unit) imp_colors

        ! BMP pixel data (BGR format, bottom-up)
        do y = height - 1, 0, -1
            do x = 0, width - 1
                idx = (y * width + x) * 4 + 1
                ! Write B, G, R
                write(unit) data(idx+2)
                write(unit) data(idx+1)
                write(unit) data(idx)
            end do
            ! No padding needed for width=1920 (1920*3 is multiple of 4)
        end do
        close(unit)
    end subroutine write_bmp

end program galton_fortran
