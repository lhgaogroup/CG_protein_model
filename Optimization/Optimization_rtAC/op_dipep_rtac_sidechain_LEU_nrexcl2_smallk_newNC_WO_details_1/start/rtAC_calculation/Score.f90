program Score
implicit none

character::inputname1*45,inputname2*45
doubleprecision::ttmin,ttmax,SSR
doubleprecision,dimension(:),allocatable::Colm,IXmin,IYmin,IXmax,IYmax
doubleprecision,dimension(:,:),allocatable::Colmx,Colmy

integer::Colmnus(4),i(2),imax,ierror,points
integer::j

write(*,*) "inputfiles name:AA,CG"
read(*,*)inputname1,inputname2
write(*,*)"x,y in AA.file;x,y in CG.file"
read(*,*)Colmnus(1),Colmnus(2),Colmnus(3),Colmnus(4)
write(*,*)"points"
read(*,*)points

open(unit=11,file=trim(adjustl(inputname1))//'.xvg',status='old',action='read')
i(1)=0
colm=0.0
do while (.True.)
    read(11,*,iostat=ierror) colm(:)
    if (ierror/=0) then
        exit
    else
        i(1)=i(1)+1
    end if
end do
close(11)
open(unit=12,file=trim(adjustl(inputname2))//'.xvg',status='old',action='read')
i(2)=0
colm=0.0
do while (.True.)
    read(12,*,iostat=ierror) colm(:)
    if (ierror/=0) then
        exit
    else
        i(2)=i(2)+1
    end if
end do
close(12)


allocate(Colm(maxval(Colmnus)))
allocate(Colmx(2,maxval(i)),Colmy(2,maxval(i)))
allocate(IXmin(maxval(i)),IYmin(maxval(i)))
allocate(IXmax(maxval(i)),IYmax(maxval(i)))


!read files
colmx=0.0
colmy=0.0
open(unit=11,file=trim(adjustl(inputname1))//'.xvg',status='old',action='read')
i(1)=0
colm=0.0
do while (.True.)
    read(11,*,iostat=ierror) colm(:)
    if (ierror/=0) then
        exit
    else
        i(1)=i(1)+1
        colmx(1,i(1))=(colm(Colmnus(1)))
        colmy(1,i(1))=(colm(Colmnus(2)))
    end if
end do
close(11)

open(unit=12,file=trim(adjustl(inputname2))//'.xvg',status='old',action='read')
i(2)=0
colm=0.0
do while (.True.)
    read(12,*,iostat=ierror) colm(:)
    if (ierror/=0) then
        exit
    else
        i(2)=i(2)+1
        colmx(2,i(2))=(colm(Colmnus(3)))
        colmy(2,i(2))=(colm(Colmnus(4)))
    end if
end do
close(12)

imax=maxval(i)
if ((Colmx(1,1) .eq. Colmx(2,1)) .and. (Colmx(1,2) .eq. Colmx(2,2)) .and. (Colmx(1,i(1)) .ne. Colmx(2,i(2))))  then
    imax=minval(i)
    write(*,*)"NOTE:the number of points in X Columns is different,it will be better to check your input file"
elseif ((Colmx(1,1) .ne. Colmx(2,1)) .or. (Colmx(1,2) .ne. Colmx(2,2)) .or. (Colmx(1,i(1)) .ne. Colmx(2,i(2)))) then
    stop "ERROR:X Columns must be the same,Please check your input file"
end if

!out min
do j=1,imax
    if (Colmy(1,j) <= Colmy(2,j))then
        IXmin(j)=Colmx(1,j)
        IYmin(j)=Colmy(1,j)

        IXmax(j)=Colmx(2,j)
        IYmax(j)=Colmy(2,j)
    else
        IXmin(j)=Colmx(2,j)
        IYmin(j)=Colmy(2,j)

        IXmax(j)=Colmx(1,j)
        IYmax(j)=Colmy(1,j)
    end if
end do

!integration

call Integration(IXmin,IYmin,imax,points,ttmin)
call Integration(IXmax,IYmax,imax,points,ttmax)

SSR=ttmin/ttmax


!out Score
write(*,'(a8,f15.6)') "ttmin = ",ttmin
write(*,'(a8,f15.6)') "ttmax = ",ttmax
write(*,'(a8,f15.6)') "SSR = ",SSR
open(unit=2,file=trim(adjustl(inputname1))//'-'//trim(adjustl(inputname2))//'.dat',status='unknown')
write(2,*)"AA file: ",inputname1
write(2,*)"CG file: ",inputname2
do j=1,imax
    write(2,*)IXmin(j),IYmin(j)
end do
write(2,*)"--------------------------"
do j=1,imax
    write(2,*)IXmax(j),IYmax(j)
end do
write(2,'(a8,f15.6)') "ttmin = ",ttmin
write(2,'(a8,f15.6)') "ttmax = ",ttmax
write(2,'(a8,f15.6)') "SSR = ",SSR



end program


subroutine Integration(colmx,colmy,i,points,tt)
implicit none

real, dimension(:), allocatable :: dT
integer                         :: columns(3),points,ierror,i,j,k
double precision                :: dr,tt
doubleprecision::colmx(i),colmy(i)
allocate(dT(points+1))

tt=0.0
do j = 1, i-1
    dr = (colmx(j+1)-colmx(j))/(points+1)
    do k = 1, points+1
        dT(k) = colmy(j) + (k-0.5)*(colmy(j+1)-colmy(j))/(points+1)
        tt = tt + dr*dT(k)
    end do
end do
deallocate(dT)

end subroutine Integration

