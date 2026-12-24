    ! get the time right now
    SUBROUTINE get_now_time(now_time) 
        IMPLICIT NONE
        real(8)::now_time
        integer,dimension(8) :: cpu_time
        call date_and_time(VALUES=cpu_time)
        now_time = cpu_time(6)*60.d0 + cpu_time(7)*1.d0 + cpu_time(8)*0.001d0
    END SUBROUTINE

    ! Found keyword in inflow.dat for next parameters read
    SUBROUTINE found_keyword(fileID,keyword)
        implicit none
        integer:: fileID, IOstatus
        character(LEN=40) :: keyword
        character(len=50) :: readString
        readString = 'null'
        IOstatus = 0
        call to_lowercase(keyword)
        do while(IOstatus.eq.0)
            read(fileID, *, IOSTAT=IOstatus) readString
            call to_lowercase(readString)
            readString = adjustl(readString)
            if (index(readString, keyword) .GT. 0) then
                exit
            endif
        enddo
        if (index(readString, keyword) .EQ. 0) then
            write(*,*) trim(keyword)//' is not found in inFlow.dat'
            stop
        endif
    END SUBROUTINE

    ! Search for an optional section keyword in inFlow.dat without aborting if absent.
    subroutine found_optional_keyword(fileID, keyword, found)
        implicit none
        integer, intent(in) :: fileID
        character(len=*), intent(in) :: keyword
        logical, intent(out) :: found
        character(len=256) :: line, key
        integer :: ios, comment, i, code

        found = .false.
        key = adjustl(keyword)
        do i = 1, len_trim(key)
            code = iachar(key(i:i))
            if (code >= iachar('A') .and. code <= iachar('Z')) key(i:i) = achar(code + 32)
        enddo
        rewind(fileID)
        do
            read(fileID, '(a)', iostat=ios) line
            if (ios /= 0) exit
            comment = index(line, '!')
            if (comment > 0) line(comment:) = ' '
            line = adjustl(line)
            if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
            do i = 1, len_trim(line)
                code = iachar(line(i:i))
                if (code >= iachar('A') .and. code <= iachar('Z')) line(i:i) = achar(code + 32)
            enddo
            if (trim(line) == trim(key)) then
                found = .true.
                exit
            endif
        enddo
    end subroutine found_optional_keyword

    ! Convert an uppercase string to lowercase
    SUBROUTINE to_lowercase(string)
        implicit none
        character:: string
        integer :: i
        do i = 1, len_trim(string)
            if (iachar(string(i:i)) .ge. iachar('A') .and. iachar(string(i:i)).le. iachar('Z')) then
                string(i:i) = achar(iachar(string(i:i)) + iachar('a') - iachar('A'))
            end if
        end do
    END SUBROUTINE

    SUBROUTINE readNextData(ifile, buffer)
        implicit none
        character(LEN=256):: buffer
        integer:: ifile, IOstatus
        do while(.true.)
            read(ifile, '(a)', IOSTAT=IOstatus) buffer
            if (IOstatus.ne.0) then
                write(*, *) 'end of file encounter in readNextData', ifile
                stop
            endif
            buffer = adjustl(buffer)
            if(buffer(1:1).ne.'#') then
                exit
            endif
        enddo
    END SUBROUTINE readNextData

    SUBROUTINE readequal(ifile)
        implicit none
        integer:: IOstatus, ifile
        character (40):: buffer
        do while(.true.)
            read(ifile, *, IOSTAT=IOstatus) buffer
            if (IOstatus.ne.0) then
                write(*, *) 'end of file encounter in readequal', ifile
                stop
            endif
            buffer = adjustl(buffer)
            if(buffer(1:1).eq.'=') then
                exit
            endif
        enddo
    END SUBROUTINE
    
    SUBROUTINE grid_value_interpolation(dh,xmin,ymin,zmin,xDim,yDim,zDim,Coord,valueIn,valueOut)
        implicit none
        integer:: xDim,yDim,zDim
        integer:: x1,y1,z1,x2,y2,z2
        real(8):: dh,xmin,ymin,zmin,Coord(3)
        real(8):: dx1,dy1,dz1,dx2,dy2,dz2
        real(8):: coffe,c1,c2,c3,c4,c5,c6,c7,c8
        real(8):: valueIn(zDim,yDim,xDim),valueOut
        !real(8):: interCoord(3)
        ! coordinate number of the surrounding grid points
        x1 = FLOOR((Coord(1)-xmin)/dh + 1)
        y1 = FLOOR((Coord(2)-ymin)/dh + 1)
        z1 = FLOOR((Coord(3)-zmin)/dh + 1)
        x2 = x1 + 1
        y2 = y1 + 1
        z2 = z1 + 1
        ! coordinate difference between the point and the surrounding grid points
        dx1 = Coord(1) - (xmin + dh*(x1 - 1))
        dy1 = Coord(2) - (ymin + dh*(y1 - 1))
        dz1 = Coord(3) - (zmin + dh*(z1 - 1))
        dx2 = dh - dx1
        dy2 = dh - dy1
        dz2 = dh - dz1
        ! interpolation coefficient
        coffe = 1.0d0/(dh*dh*dh)
        c1 = dx2*dy2*dz2*coffe
        c2 = dx2*dy2*dz1*coffe
        c3 = dx2*dy1*dz2*coffe
        c4 = dx1*dy2*dz2*coffe
        c5 = dx2*dy1*dz1*coffe
        c6 = dx1*dy2*dz1*coffe
        c7 = dx1*dy1*dz2*coffe
        c8 = dx1*dy1*dz1*coffe
        ! interpolation
        valueOut = c1*valueIn(z1,y1,x1) + c2*valueIn(z2,y1,x1) + c3*valueIn(z1,y2,x1) + c4*valueIn(z1,y1,x2) + &
                   c5*valueIn(z2,y2,x1) + c6*valueIn(z2,y1,x2) + c7*valueIn(z1,y2,x2) + c8*valueIn(z2,y2,x2)
        ! test interpolation coordinate
        !interCoord(1) = c1*(xmin + dh*(x1 - 1)) + c2*(xmin + dh*(x1 - 1)) + c3*(xmin + dh*(x1 - 1)) + c4*(xmin + dh*(x2 - 1)) + &
        !                c5*(xmin + dh*(x1 - 1)) + c6*(xmin + dh*(x2 - 1)) + c7*(xmin + dh*(x2 - 1)) + c8*(xmin + dh*(x2 - 1))
        !interCoord(2) = c1*(ymin + dh*(y1 - 1)) + c2*(ymin + dh*(y1 - 1)) + c3*(ymin + dh*(y2 - 1)) + c4*(ymin + dh*(y1 - 1)) + &
        !                c5*(ymin + dh*(y2 - 1)) + c6*(ymin + dh*(y1 - 1)) + c7*(ymin + dh*(y2 - 1)) + c8*(ymin + dh*(y2 - 1))
        !interCoord(3) = c1*(zmin + dh*(z1 - 1)) + c2*(zmin + dh*(z2 - 1)) + c3*(zmin + dh*(z1 - 1)) + c4*(zmin + dh*(z1 - 1)) + &
        !                c5*(zmin + dh*(z2 - 1)) + c6*(zmin + dh*(z2 - 1)) + c7*(zmin + dh*(z1 - 1)) + c8*(zmin + dh*(z2 - 1))
    END SUBROUTINE

    SUBROUTINE  write_parameter_check_file(filename)
        use FlowCondition
        use FluidDomain
        use LBMBlockComm
        implicit none
        character(LEN=40):: filename
        open(111,file=filename)
        write(111,'(A      )')'===================================================================='
        write(111,'(A,F20.10)')'Re   =', flow%Re
        write(111,'(A,F20.10)')'den  =', flow%denIn
        write(111,'(A      )')'===================================================================='
        write(111,'(A,F20.10)')'Nu   =', flow%Nu
        write(111,'(A,F20.10)')'Mu   =', flow%Mu
        write(111,'(A      )')'===================================================================='
        write(111,'(A,F20.10)')'Lref =', flow%Lref
        write(111,'(A,F20.10)')'Uref =', flow%Uref
        write(111,'(A,F20.10)')'Tref =', flow%Tref
        write(111,'(A,F20.10)')'Aref =', flow%Aref
        write(111,'(A,F20.10)')'Pref =', flow%Pref
        write(111,'(A,F20.10)')'Eref =', flow%Eref
        write(111,'(A,F20.10)')'Fref =', flow%Fref
        call write_parameter_blocks(blockTreeRoot)
        close(111)

        contains

        recursive subroutine write_parameter_blocks(treenode)
            implicit none
            integer:: treenode,i,j,s
            character(len=4):: IDstr
            write(IDstr,'(I4.4)')LBMblks(treenode)%ID
            write(111,'(A,A,A  )')'========================== BlockID = ',IDstr,' =========================='
            write(111,'(A,F20.10)')'Tau  =', LBMblks(treenode)%tau
            write(111,'(A,F20.10)')'Omega=', LBMblks(treenode)%Omega
            write(111,'(A,A    )')'--------------------------------------------------------------------'
            write(IDstr,'(I4.4)')LBMblks(treenode)%carriedBodies(0)
            write(111,'(A,A    )') 'carryBodies : ', IDstr
            write(111,'(A      )', advance='no') 'bodyIDs     :'
            do i=1,LBMblks(treenode)%carriedBodies(0)
                write(IDstr,'(I4.4)')LBMblks(treenode)%carriedBodies(i)
                write(111,'(A,A    )', advance='no') ' ', IDstr
            enddo
            write(111,'(A      )') ''
            write(111,'(A      )', advance='no') 'sonBlocks   :'
            do j=1,blockTree(treenode)%nsons
                s = blockTree(treenode)%sons(j)
                write(IDstr,'(I4.4)')s
                write(111,'(A,A    )', advance='no') ' ', IDstr
            enddo
            do j=1,blockTree(treenode)%nsons
                s = blockTree(treenode)%sons(j)
                write(111,'(A      )') ''
                call write_parameter_blocks(s)
            enddo
            end subroutine
    END SUBROUTINE