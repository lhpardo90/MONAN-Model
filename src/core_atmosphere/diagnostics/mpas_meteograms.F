module mpas_meteograms
    use mpas_kind_types, only : RKIND, R8KIND, I8KIND, StrKIND
    use mpas_derived_types, only : domain_type, block_type, MPAS_pool_type, &
        MPAS_time_type, MPAS_NOW, MPAS_START_TIME, MPAS_STOP_TIME, MPAS_LOG_CRIT
    use mpas_pool_routines
    use mpas_timekeeping
    use mpas_dmpar, only : IO_NODE, mpas_dmpar_bcast_int, mpas_dmpar_bcast_char, &
        mpas_dmpar_min_real, mpas_dmpar_min_int
    use mpas_log, only : mpas_log_write
    use mpas_constants, only : rvord
    use netcdf
    implicit none
    private
    public :: meteograms_setup, meteograms_write, meteograms_cleanup

    integer, parameter :: nf=18
    real(R8KIND), parameter :: fill=-9.0e30_R8KIND

    character(len=24), parameter :: names(nf) = [character(len=24) :: &
        'pressure','temperature','u','v','w','qv','qc','qi','qr','qs','qg', &
        'cloud_water_specific','cloud_ice_specific','rh','rho_dry','ni','nr','nc']

    character(len=12), parameter :: units(nf) = [character(len=12) :: &
        'Pa','K','m s-1','m s-1','m s-1', &
        'kg kg-1','kg kg-1','kg kg-1','kg kg-1','kg kg-1','kg kg-1', &
        'kg kg-1','kg kg-1','%','kg m-3','kg-1','kg-1','kg-1']

    character(len=3), parameter :: surface_names(3) = ['t2m','u10','v10']

    type station_type
        character(len=64) :: name=''
        real(RKIND) :: latitude=0, longitude=0, distance=0
        type(block_type), pointer :: block => null()
        integer :: cell=0, nlev=0, ncid=-1, record=0, tid=-1
        integer :: ids(nf), sids(3)
    end type

    type(station_type), allocatable :: stations(:)
    logical :: enabled=.false.
    integer :: interval_s=60
    integer(I8KIND) :: last_written=-huge(0_I8KIND)
    type(MPAS_time_type) :: first_time, last_time
    character(len=StrKIND) :: time_units, segment, scheme

contains

    subroutine fatal(message)
        character(len=*), intent(in) :: message
        call mpas_log_write('METEOGRAM: '//trim(message), messageType=MPAS_LOG_CRIT)
    end subroutine fatal


    subroutine nc_check(status)
        integer, intent(in) :: status
        if (status /= nf90_noerr) call fatal(nf90_strerror(status))
    end subroutine nc_check


    subroutine next_line(unit, line, status)
        integer, intent(in) :: unit
        character(len=*), intent(out) :: line
        integer, intent(out) :: status

        do
            read(unit,'(a)',iostat=status) line
            if (status /= 0) return
            line=adjustl(line)
            if (len_trim(line)==0) cycle
            if (line(1:1)=='#') cycle
            return
        enddo
    end subroutine next_line


    integer function scalar_index(pool, name) result(index)
        type(MPAS_pool_type), intent(in) :: pool
        character(len=*), intent(in) :: name
        integer, pointer :: ptr

        nullify(ptr)
        call mpas_pool_get_dimension(pool,'index_'//trim(name),ptr)
        index=0
        if (associated(ptr)) index=ptr
    end function scalar_index


    integer(I8KIND) function seconds_between(a, b) result(total)
        type(MPAS_time_type), intent(in) :: a, b
        integer :: days
        integer(I8KIND) :: seconds

        ! This branch returns days separately from S_i8.
        call mpas_get_timeInterval(a-b,DD=days,S_i8=seconds)
        total=int(days,I8KIND)*86400_I8KIND+seconds
    end function seconds_between


    subroutine meteograms_setup(domain)
        type(domain_type), intent(inout) :: domain
        type(MPAS_pool_type), pointer :: configs, mesh
        type(block_type), pointer :: block, best_block
        logical, pointer :: flag
        integer, pointer :: interval_ptr, nlocal, nlev
        real(RKIND), pointer :: dt, lat(:), lon(:), max_distance
        character(len=StrKIND), pointer :: path, start_text, stop_text, text
        character(len=StrKIND) :: line, stamp
        integer :: unit, status, n, s, j, best_cell, candidate, owner, ierr
        integer(I8KIND) :: offset, span
        real(RKIND) :: rad, d, best, global_best, lat0, lon0
        type(MPAS_time_type) :: now

        configs => domain%blocklist%configs
        call mpas_pool_get_config(configs,'config_meteogram_enable',flag)
        enabled=flag
        if (.not. enabled) return

#if defined(MPAS_OPENACC) || defined(_OPENACC)
        call fatal('This writer supports CPU builds only.')
#endif

        call mpas_pool_get_config(configs,'config_microp_scheme',text)
        scheme=text

        select case(trim(scheme))
        case('mp_thompson','mp_thompson_aerosols','mp_wsm6')
        case default
            call fatal('Supported microphysics: Thompson, aerosol Thompson, WSM6.')
        end select

        call mpas_pool_get_config(configs,'config_pbl_scheme',text)
        if (trim(text)/='bl_mynn' .and. trim(text)/='bl_ysu') &
            call fatal('This writer requires MYNN or YSU near-surface diagnostics.')

        call mpas_pool_get_config(configs,'config_meteogram_interval_s',interval_ptr)
        interval_s=interval_ptr
        call mpas_pool_get_config(configs,'config_dt',dt)

        if (dt<1.0_RKIND) call fatal('Use an integer timestep >= 1 second.')
        if (abs(dt-real(nint(dt),RKIND))>1.e-6_RKIND) &
            call fatal('Use an integer-second timestep.')
        if (interval_s<=0) call fatal('Meteogram interval must be positive.')
        if (mod(interval_s,nint(dt))/=0) &
            call fatal('Output interval must be a multiple of dt.')

        call mpas_pool_get_config(configs,'config_meteogram_start_time',start_text)
        call mpas_pool_get_config(configs,'config_meteogram_stop_time',stop_text)

        now=mpas_get_clock_time(domain%clock,MPAS_NOW)
        first_time=mpas_get_clock_time(domain%clock,MPAS_START_TIME)
        last_time=mpas_get_clock_time(domain%clock,MPAS_STOP_TIME)

        if (trim(start_text)/='initial_time') then
            call mpas_set_time(first_time,dateTimeString=trim(start_text),ierr=ierr)
            if (ierr/=0) call fatal('Invalid meteogram start time.')
        endif

        if (trim(stop_text)/='final_time') then
            call mpas_set_time(last_time,dateTimeString=trim(stop_text),ierr=ierr)
            if (ierr/=0) call fatal('Invalid meteogram stop time.')
        endif

        if (last_time<first_time) call fatal('Stop time precedes start time.')

        offset=seconds_between(now,first_time)
        if (mod(offset,int(nint(dt),I8KIND))/=0) &
            call fatal('Meteogram start must align with model timestep grid.')

        span=seconds_between(last_time,first_time)
        if (mod(span,int(interval_s,I8KIND))/=0) &
            call fatal('Meteogram stop must align with output interval.')

        call mpas_get_time(first_time,dateTimeString=stamp)
        stamp(11:11)=' '
        time_units='seconds since '//trim(stamp)

        call mpas_get_time(now,dateTimeString=segment)
        do j=1,len_trim(segment)
            if (segment(j:j)==':') segment(j:j)='.'
        enddo
        last_written=-huge(0_I8KIND)

        call mpas_pool_get_config(configs,'config_meteogram_stations',path)

        n=0
        if (domain%dminfo%my_proc_id==IO_NODE) then
            open(newunit=unit,file=trim(path),status='old',action='read',iostat=status)
            if (status/=0) call fatal('Cannot open '//trim(path))
            do
                call next_line(unit,line,status)
                if (status<0) exit
                if (status/=0) call fatal('Error reading station list.')
                n=n+1
            enddo
            rewind(unit)
        endif

        call mpas_dmpar_bcast_int(domain%dminfo,n)
        if (n<1) call fatal('No stations supplied.')
        allocate(stations(n))

        do s=1,n
            if (domain%dminfo%my_proc_id==IO_NODE) then
                call next_line(unit,line,status)
                if (status/=0) call fatal('Error rereading station list.')
            endif

            call mpas_dmpar_bcast_char(domain%dminfo,line)
            read(line,*,iostat=status) stations(s)%latitude, stations(s)%longitude, stations(s)%name

            if (status/=0) call fatal('Expected latitude longitude station_name.')
            if (abs(stations(s)%latitude)>90 .or. abs(stations(s)%longitude)>180) &
                call fatal('Invalid station coordinates.')

            if (verify(trim(stations(s)%name), &
                'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_')/=0) &
                call fatal('Station names must contain only letters, digits and underscores.')

            do j=1,s-1
                if (stations(j)%name==stations(s)%name) call fatal('Duplicate station name.')
            enddo
        enddo

        if (domain%dminfo%my_proc_id==IO_NODE) close(unit)

        call mpas_pool_get_config(configs,'config_meteogram_max_distance_km',max_distance)
        if (max_distance<=0) call fatal('Maximum station distance must be positive.')

        rad=acos(-1.0_RKIND)/180.0_RKIND

        do s=1,n
            lat0=stations(s)%latitude*rad
            lon0=stations(s)%longitude*rad
            best=huge(1.0_RKIND)
            best_cell=0
            nullify(best_block)

            block => domain%blocklist
            do while (associated(block))
                call mpas_pool_get_subpool(block%structs,'mesh',mesh)
                call mpas_pool_get_dimension(mesh,'nCellsSolve',nlocal)
                call mpas_pool_get_array(mesh,'latCell',lat)
                call mpas_pool_get_array(mesh,'lonCell',lon)

                do j=1,nlocal
                    d=sin((lat(j)-lat0)/2)**2+cos(lat(j))*cos(lat0)*sin((lon(j)-lon0)/2)**2
                    if (d<best) then
                        best=d
                        best_cell=j
                        best_block => block
                    endif
                enddo

                block => block%next
            enddo

            call mpas_dmpar_min_real(domain%dminfo,best,global_best)
            if (global_best>1.0_RKIND) call fatal('No valid station cell found.')

            stations(s)%distance=2*6371000.0_RKIND*asin(sqrt(max(0.0_RKIND,global_best)))
            if (stations(s)%distance>1000*max_distance) &
                call fatal('Station too far from mesh: '//trim(stations(s)%name))

            candidate=huge(1)
            if (best==global_best .and. best_cell>0) candidate=domain%dminfo%my_proc_id
            call mpas_dmpar_min_int(domain%dminfo,candidate,owner)

            if (owner==domain%dminfo%my_proc_id) then
                stations(s)%block => best_block
                stations(s)%cell=best_cell
                call mpas_pool_get_subpool(best_block%structs,'mesh',mesh)
                call mpas_pool_get_dimension(mesh,'nVertLevels',nlev)
                stations(s)%nlev=nlev
            endif
        enddo
    end subroutine meteograms_setup


    subroutine open_station(st)
        type(station_type), intent(inout) :: st
        type(MPAS_pool_type), pointer :: mesh
        real(RKIND), pointer :: z(:,:), lat(:), lon(:)
        integer, pointer :: cellid(:)
        integer :: id, zd, td, hz, hm, f, c
        real(RKIND) :: degrees
        character(len=StrKIND) :: filename

        c=st%cell
        degrees=180.0_RKIND/acos(-1.0_RKIND)

        call mpas_pool_get_subpool(st%block%structs,'mesh',mesh)
        call mpas_pool_get_array(mesh,'zgrid',z)
        call mpas_pool_get_array(mesh,'latCell',lat)
        call mpas_pool_get_array(mesh,'lonCell',lon)
        call mpas_pool_get_array(mesh,'indexToCellID',cellid)

        filename='meteogram_'//trim(st%name)//'_'//trim(segment)//'.nc'
        call nc_check(nf90_create(trim(filename),ior(nf90_noclobber,nf90_64bit_offset),id))
        st%ncid=id

        call nc_check(nf90_def_dim(id,'height',st%nlev,zd))
        call nc_check(nf90_def_dim(id,'time',nf90_unlimited,td))
        call nc_check(nf90_def_var(id,'time',nf90_double,[td],st%tid))
        call nc_check(nf90_put_att(id,st%tid,'units',trim(time_units)))
        call nc_check(nf90_put_att(id,st%tid,'calendar','proleptic_gregorian'))

        call nc_check(nf90_def_var(id,'height',nf90_double,[zd],hz))
        call nc_check(nf90_put_att(id,hz,'units','m'))
        call nc_check(nf90_put_att(id,hz,'positive','up'))
        call nc_check(nf90_put_att(id,hz,'long_name','layer midpoint height above local ground'))

        call nc_check(nf90_def_var(id,'height_msl',nf90_double,[zd],hm))
        call nc_check(nf90_put_att(id,hm,'units','m'))
        call nc_check(nf90_put_att(id,hm,'long_name','layer midpoint geometric height above mean sea level'))

        call nc_check(nf90_put_att(id,nf90_global,'station_name',trim(st%name)))
        call nc_check(nf90_put_att(id,nf90_global,'requested_latitude',st%latitude))
        call nc_check(nf90_put_att(id,nf90_global,'requested_longitude',st%longitude))
        call nc_check(nf90_put_att(id,nf90_global,'sampled_latitude',lat(c)*degrees))
        call nc_check(nf90_put_att(id,nf90_global,'sampled_longitude', &
            modulo(lon(c)*degrees+180.0_RKIND,360.0_RKIND)-180.0_RKIND))
        call nc_check(nf90_put_att(id,nf90_global,'distance_to_cell_m',st%distance))
        call nc_check(nf90_put_att(id,nf90_global,'cell_id',cellid(c)))
        call nc_check(nf90_put_att(id,nf90_global,'terrain_height_m',z(1,c)))
        call nc_check(nf90_put_att(id,nf90_global,'microphysics',trim(scheme)))
        call nc_check(nf90_put_att(id,nf90_global,'sampling','nearest cell; instantaneous'))
        call nc_check(nf90_put_att(id,nf90_global,'interval_seconds',interval_s))
        call nc_check(nf90_put_att(id,nf90_global,'unavailable_fields','ns ng qh nh'))

        do f=1,nf
            call nc_check(nf90_def_var(id,trim(names(f)),nf90_double,[zd,td],st%ids(f)))
            call nc_check(nf90_put_att(id,st%ids(f),'units',trim(units(f))))
            call nc_check(nf90_put_att(id,st%ids(f),'_FillValue',fill))
            call nc_check(nf90_put_att(id,st%ids(f),'cell_methods','time: point'))

            if (f>=6 .and. f<=11) &
                call nc_check(nf90_put_att(id,st%ids(f),'mass_basis','kg per kg dry air'))

            if (f==12 .or. f==13) &
                call nc_check(nf90_put_att(id,st%ids(f),'mass_basis', &
                'kg per kg total moist mass, including vapor and five condensate species'))

            if (f>=16) &
                call nc_check(nf90_put_att(id,st%ids(f),'mass_basis','number per kg dry air'))
        enddo

        call nc_check(nf90_put_att(id,st%ids(5),'definition','average of bounding interface w'))
        call nc_check(nf90_put_att(id,st%ids(14),'definition', &
            '100*e/es_liquid(T); Bolton es; supersaturation retained'))

        if (trim(scheme)=='mp_wsm6') then
            call nc_check(nf90_put_att(id,st%ids(16),'availability','not provided by WSM6; missing'))
            call nc_check(nf90_put_att(id,st%ids(17),'availability','not provided by WSM6; missing'))
        endif

        if (trim(scheme)=='mp_thompson_aerosols') then
            call nc_check(nf90_put_att(id,st%ids(18),'definition','native prognostic nc'))
        else
            call nc_check(nf90_put_att(id,st%ids(18),'definition', &
                'prescribed volumetric cloud number / dry density; zero where qc <= 1e-12 kg/kg'))
        endif

        do f=1,3
            call nc_check(nf90_def_var(id,surface_names(f),nf90_double,[td],st%sids(f)))
            if (f==1) then
                call nc_check(nf90_put_att(id,st%sids(f),'units','K'))
            else
                call nc_check(nf90_put_att(id,st%sids(f),'units','m s-1'))
            endif
        enddo

        call nc_check(nf90_enddef(id))

        call nc_check(nf90_put_var(id,hz, &
            0.5_RKIND*(z(1:st%nlev,c)+z(2:st%nlev+1,c))-z(1,c)))

        call nc_check(nf90_put_var(id,hm, &
            0.5_RKIND*(z(1:st%nlev,c)+z(2:st%nlev+1,c))))
    end subroutine open_station


    subroutine write_station(st, seconds)
        use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
        type(station_type), intent(inout) :: st
        integer(I8KIND), intent(in) :: seconds
        type(MPAS_pool_type), pointer :: mesh, state, diag, phys
        real(RKIND), pointer :: scalars(:,:,:), th(:,:), exner(:,:), pb(:,:), pp(:,:)
        real(RKIND), pointer :: rz(:,:), zz(:,:), u(:,:), v(:,:), w(:,:), ntc(:), surface(:)
        real(R8KIND) :: a(st%nlev,nf), mass, es, vapor, density, temperature, pressure, qv
        real(R8KIND) :: prescribed
        integer :: c, k, f, index, indices(6), record
        character(len=2), parameter :: species(6)=['qv','qc','qi','qr','qs','qg']

        if (st%ncid<0) call open_station(st)
        c=st%cell

        call mpas_pool_get_subpool(st%block%structs,'mesh',mesh)
        call mpas_pool_get_subpool(st%block%structs,'state',state)
        call mpas_pool_get_subpool(st%block%structs,'diag',diag)
        call mpas_pool_get_subpool(st%block%structs,'diag_physics',phys)

        call mpas_pool_get_array(state,'scalars',scalars,1)
        call mpas_pool_get_array(state,'theta_m',th,1)
        call mpas_pool_get_array(state,'rho_zz',rz,1)
        call mpas_pool_get_array(state,'w',w,1)
        call mpas_pool_get_array(mesh,'zz',zz)
        call mpas_pool_get_array(diag,'exner',exner)
        call mpas_pool_get_array(diag,'pressure_base',pb)
        call mpas_pool_get_array(diag,'pressure_p',pp)
        call mpas_pool_get_array(diag,'uReconstructZonal',u)
        call mpas_pool_get_array(diag,'uReconstructMeridional',v)

        do f=1,6
            indices(f)=scalar_index(state,species(f))
            if (indices(f)<1) call fatal('Missing required scalar '//species(f))
        enddo

        a=fill
        do f=1,6
            a(:,f+5)=real(scalars(indices(f),:,c),R8KIND)
        enddo

        do k=1,st%nlev
            qv=a(k,6)
            pressure=real(pb(k,c),R8KIND)+real(pp(k,c),R8KIND)
            temperature=real(th(k,c),R8KIND)*real(exner(k,c),R8KIND)/(1+real(rvord,R8KIND)*qv)
            density=real(rz(k,c),R8KIND)*real(zz(k,c),R8KIND)

            if (pressure<=0 .or. temperature<=0 .or. density<=0 .or. qv<0) &
                call fatal('Invalid thermodynamic state at '//trim(st%name))

            a(k,1)=pressure
            a(k,2)=temperature
            a(k,3)=u(k,c)
            a(k,4)=v(k,c)
            a(k,5)=0.5_R8KIND*(real(w(k,c),R8KIND)+real(w(k+1,c),R8KIND))

            mass=1.0_R8KIND+sum(a(k,6:11))
            if (mass<=0) call fatal('Invalid total moist mass.')

            a(k,12)=a(k,7)/mass
            a(k,13)=a(k,8)/mass

            es=611.2_R8KIND*exp(17.67_R8KIND*(temperature-273.15_R8KIND)/(temperature-29.65_R8KIND))
            vapor=pressure*qv/(1.0_R8KIND/real(rvord,R8KIND)+qv)
            a(k,14)=100.0_R8KIND*vapor/es
            a(k,15)=density
        enddo

        if (trim(scheme)/='mp_wsm6') then
            index=scalar_index(state,'ni')
            if (index>0) a(:,16)=real(scalars(index,:,c),R8KIND)

            index=scalar_index(state,'nr')
            if (index>0) a(:,17)=real(scalars(index,:,c),R8KIND)
        endif

        if (trim(scheme)=='mp_thompson_aerosols') then
            index=scalar_index(state,'nc')
            if (index>0) a(:,18)=real(scalars(index,:,c),R8KIND)
        else
            prescribed=3.0e8_R8KIND

            if (trim(scheme)=='mp_thompson') then
                call mpas_pool_get_array(phys,'nt_c',ntc)
                prescribed=real(ntc(c),R8KIND)
            endif

            a(:,18)=0.0_R8KIND
            where (a(:,7)>1.e-12_R8KIND) a(:,18)=prescribed/a(:,15)
        endif

        if (.not. all(ieee_is_finite(a))) &
            call fatal('Nonfinite profile at '//trim(st%name))

        st%record=st%record+1
        record=st%record

        call nc_check(nf90_put_var(st%ncid,st%tid, &
            [real(seconds,R8KIND)],start=[record],count=[1]))

        do f=1,nf
            call nc_check(nf90_put_var(st%ncid,st%ids(f),reshape(a(:,f),[st%nlev,1]), &
                start=[1,record],count=[st%nlev,1]))
        enddo

        do f=1,3
            call mpas_pool_get_array(phys,surface_names(f),surface)
            if (.not. ieee_is_finite(surface(c))) call fatal('Nonfinite surface diagnostic.')

            call nc_check(nf90_put_var(st%ncid,st%sids(f),[real(surface(c),R8KIND)], &
                start=[record],count=[1]))
        enddo

        call nc_check(nf90_sync(st%ncid))
    end subroutine write_station


    subroutine meteograms_write(domain)
        type(domain_type), intent(in) :: domain
        type(MPAS_time_type) :: now
        integer(I8KIND) :: seconds
        integer :: s

        if (.not. enabled) return

        now=mpas_get_clock_time(domain%clock,MPAS_NOW)
        if (now<first_time .or. now>last_time) return

        seconds=seconds_between(now,first_time)
        if (mod(seconds,int(interval_s,I8KIND))/=0) return
        if (seconds==last_written) return

        do s=1,size(stations)
            if (associated(stations(s)%block)) call write_station(stations(s),seconds)
        enddo

        last_written=seconds
    end subroutine meteograms_write


    subroutine meteograms_cleanup()
        integer :: s

        if (.not. allocated(stations)) return

        do s=1,size(stations)
            if (stations(s)%ncid>=0) call nc_check(nf90_close(stations(s)%ncid))
        enddo

        deallocate(stations)
        enabled=.false.
    end subroutine meteograms_cleanup

end module mpas_meteograms
