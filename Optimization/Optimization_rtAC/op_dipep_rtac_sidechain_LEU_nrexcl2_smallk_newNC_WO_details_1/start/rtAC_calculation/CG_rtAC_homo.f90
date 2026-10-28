program CG_rtAC_homo
    implicit none
    real                                                    :: dr_b
    integer                                                             ::slice_b_min,slice_b_max,b_b_slice,num,total_beads,temp_n,temp_bead_num
    character                                                         ::char1*200,char2*200,char3*200,in_name*200,ndx_name*200,mass_name*200,a*200,b*200,c*200,d*200,b_type_name*200,line*200,temp_str*200
    real,dimension(:)::pos1(3),pos2(3),pos3(3),pos4(3),temp_sum_of_pos(3),temp_sum_sum_of_pos(3),temp_centroid_of_peptide(3)
    integer                                      ::num_mol,num_fra,num_beads
    real,dimension(:),allocatable::n_molecule,n_frame
    real,dimension(:,:),allocatable :: pos,bond_d_matrix,cog_of_centroid
    real,dimension(:,:,:),allocatable ::pos_database
    real,dimension(:),allocatable ::mass_database
    integer,dimension(:),allocatable ::num_index
    character(len=:),dimension(:),allocatable ::type_name
    integer,dimension(:,:),allocatable::index_type_database
    integer                                                             ::i,ii,iii,iiii,b_type,ios
    real::b_b,x,temp_sum_of_mass

    
    
    dr_b=0.050
    slice_b_min=int(0.0/dr_b)+1
    slice_b_max=int(4.0/dr_b)+1
    
    
    write(*,*) 'frame mol beads :'
    read(*,*) num_fra,num_mol,num_beads
    
    write(*,*) 'bead type number:'
    read(*,*) b_type
    
   write(*,*) 'file: gro name, index name, mass name '
    read(*,*) in_name, ndx_name, mass_name
    
    
    
    !allocate(n_molecule(num_mol),n_frame(num_fra+1))
    !allocate(pos(3,num_beads))
    
    !b_type=3
    allocate(bond_d_matrix(slice_b_max+100,b_type))
    bond_d_matrix=0
    !(pos_database(b_type,index,x/y/z))
    
    !pos_database(x/y/z, 同一类type中的位置，type类型)点记录的是坐标
    allocate(pos_database(3,10000,b_type))
    allocate(mass_database(num_beads))
    !记录一个type内包含多少index号
    allocate(num_index(b_type))
    !记录一个type的名称
    allocate(character(len=10) ::type_name(b_type))
    !index_type_database(同一类type中的位置1-n，type类型)点记录的是在gro中的index
    allocate(index_type_database(10000,b_type))
    
    
    !num_fra=5
     !记录某一帧下每个肽质心的几何平均，cog_of_centroid(x/y/z,帧)
    allocate(cog_of_centroid(3,num_fra+1))
    cog_of_centroid=0.0
    
    !ndx_name='bead_index.ndx'
    !in_name='GG_AAmappingCG_cluster.gro'
    open(unit=11,file=in_name,status='old',action='read')
    open(unit=12,file=ndx_name,status='old',action='read')
    open(unit=13,file=mass_name,status='old',action='read')
    
    open(unit=14,file='rtAC_distribution.dat')
    
    
    ! 读取index文件
    do i=1, b_type
        !读取[ type ] 名
        read(12,*) a,b_type_name,a
        !记录type名称
        type_name(i) = b_type_name
        read(12,'(A)') line
        temp_str = adjustl(line)
        line=temp_str
        temp_n=0
        
        
        !循环读取一个[ type ]对应的各个原子坐标
        do
            ! 尝试读取一个数字
            read(line, *, iostat=ios) num
            if (ios /= 0) exit
            temp_n=temp_n+1
            !write(*,*) num
            !记录每一个index号
            index_type_database(temp_n,i) = num
            line = adjustl(line(index(line, ' '):))
            !write(*,*) line
        enddo
        
        !每一个type有多少种index多少种记录下来
        num_index(i)=temp_n
        
        
        
    enddo

    
    read(11,*) char1
    read(11,*) total_beads
    ! 读取mass.dat文件(注意这里面mass的数量与珠子数相当，而不与type数对应)
    write(*,*) '   .gro_name   mass_name        mass'
    do i=1, num_beads
         read(13,*) a,mass_database(i)
         read(11,*) b,b
         write(*,'(2A12,f12.3)') trim(b),trim(a),mass_database(i)
    enddo
    rewind(11)
    
    
    read(11,*) char1
    read(11,*) total_beads
    !pos(1/2/3分别表示x/y/z，第几个珠子)
    allocate(pos(3,total_beads))
    !将读取指针返回文件开头
    rewind(11)
    
    if (total_beads /= num_mol*num_beads) then
        write(*,*) 'num_mol/num_beads maybe wrong! (not equals to total_beads)'
        stop 1
        endif
    

    !帧循环开始
    do i=1, num_fra+1
        !跳过前两行
        read(11,*) char1
        read(11,*) char1
        
        ! 将一帧内原子坐标读取并保存至pos(x/y/z, num)
        do ii=1, total_beads
            read(11,*) char1,char2,char3,pos(:,ii)
        enddo
        
        
        !按照不同的type开始统计,将珠子按种类分别存在 pos_database中(为后续分类统计距离做准备)
        do ii=1, b_type
            !循环一个type里面的不同index
          do iii=1,num_index(ii)
              pos_database(:,iii,ii) = pos(:,index_type_database(iii,ii))
            enddo
        enddo
        
        
        !计算每个二肽的质心，再求   几何     平均!!!(该部分需要使用每个珠子的质量)
        !对于一帧，先归0
        !该变量为求一个二肽质心时!∑mi*xi
        temp_sum_of_pos=0.0
        !m求和
        temp_sum_of_mass=0.0
        
        !该变量为对所有质心做  几何  平均!!
        temp_sum_sum_of_pos=0.0
        
        !针对某一帧的若干分子循环
        do ii=1,num_mol
            !针对某一分子的若干珠子循环
            do iii=1,num_beads
                !∑mi*xi
                temp_bead_num = (ii-1)*num_beads+iii
                temp_sum_of_pos(:)=temp_sum_of_pos(:)+pos(:,temp_bead_num)*mass_database(iii)
                !∑mi
                temp_sum_of_mass=temp_sum_of_mass+mass_database(iii)
            enddo
            !求一个肽的质心
            temp_centroid_of_peptide(:)=temp_sum_of_pos(:)/temp_sum_of_mass
            !针对一个分子，在上一个循环内的两个求和量∑mi temp_sum_of_mass和∑mi*xi temp_sum_of_pos都要归0
            temp_sum_of_mass=0.0
            temp_sum_of_pos=0.0
            
            !累加
            temp_sum_sum_of_pos(:)=temp_sum_sum_of_pos(:)+temp_centroid_of_peptide(:)
        
        enddo
        !针对一帧，取几何平均!
        cog_of_centroid(:,i)=temp_sum_sum_of_pos(:)/num_mol
        
        
    
        
        !开始统计键长分布
        do ii=1, b_type
            !循环一个type里面的不同index
          do iii=1,num_index(ii)
              b_b=0
              pos1=0
              pos2=0
              !pos1一直为该帧体系的质心
              pos1(:)=cog_of_centroid(:,i)
              !pos2代表该帧下ii号type下iii的index对应的珠子
              pos2(:)=pos_database(:,iii,ii)
              call cal_bond( pos1,pos2,b_b)
              b_b_slice=int(b_b/dr_b)+1
              !bond_d_matrix记录了ii号type中每个slice对应的数目(注意二维出现的顺序与原脚本相反)
              !第一维为slice号，第二位记录type类型
              bond_d_matrix(b_b_slice,ii)=bond_d_matrix(b_b_slice,ii)+1
          enddo
        enddo
        
    !write(*,*) pos1
    
    
    !跳过最后一行
    read(11,*) char1
    !帧循环结束
    enddo
    
    
    
        !这一部分输出键JIAO分布@@@@@@
         write(14,'(A2,A5,A3\)') '##','Bins',' '
        do ii=1,b_type
            write(c,'(I2)') ii
            write(14,'(A7,A3\)') trim(c)//'_'//trim(type_name(ii)),' '
        enddo
        write(14,*)  !跳转到下一行
       
        
   do iii=slice_b_min,slice_b_max
                x=(iii-1)*dr_b
                write(14,'(F7.4,A3\)') x,' '
                
                do ii=1,b_type
                    x=(iii-1)*dr_b
                    write(14,'(F7.4,A3\)') bond_d_matrix(iii,ii)/real(num_fra+1)/num_index(ii)/dr_b,' '
                enddo
                write(14,*)  !跳转到下一行
            
     enddo
     close(14)
    
    
    
    
    
    
    
    
    
    
    
end program




SUBROUTINE cal_bond ( bead_1,bead_2,BB_length )
IMPLICIT NONE
REAL,INTENT(IN) :: bead_1(3),bead_2(3)
REAL,INTENT(OUT) :: BB_length

BB_length=sqrt((bead_1(1)-bead_2(1))**2+(bead_1(2)-bead_2(2))**2+(bead_1(3)-bead_2(3))**2)

END SUBROUTINE cal_bond



SUBROUTINE cal_angle ( bead_1,bead_2,bead_3,BBB_angle )
IMPLICIT NONE
REAL,INTENT(IN) :: bead_1(3),bead_2(3),bead_3(3)
REAL,INTENT(OUT) :: BBB_angle


REAL :: R21(3),R23(3),Rm21,Rm23

        R21(:)=bead_1(:)-bead_2(:)
        R23(:)=bead_3(:)-bead_2(:)
        Rm21=sqrt(dot_product(R21,R21))
        Rm23=sqrt(dot_product(R23,R23))
        if (dot_product(R21,R23)/( Rm21*Rm23 ) >=1.0) then
            BBB_angle=0.0
        else if (dot_product(R21,R23)/( Rm21*Rm23 )<=-1.0)then
            BBB_angle=180.0
        else
            BBB_angle=acos(dot_product(R21,R23)/( Rm21*Rm23))/3.141592654*180
        endif

END SUBROUTINE cal_angle


SUBROUTINE cal_dihedral ( bead_1,bead_2,bead_3,bead_4,BBBB_dihedral )
IMPLICIT NONE
REAL,INTENT(IN) :: bead_1(3),bead_2(3),bead_3(3),bead_4(3)
REAL,INTENT(OUT) :: BBBB_dihedral
REAL :: R21(3),R32(3),R43(3)
REAL :: n1(3),n2(3),n12(3)
REAL :: n1_abs,n2_abs,n12_abs,R32_abs

        R21(:)=bead_1(:)-bead_2(:)
        R32(:)=bead_2(:)-bead_3(:)
        R43(:)=bead_3(:)-bead_4(:)
        call cross_product(R21,R32,n1)
        call cross_product(R32,R43,n2)
        call cross_product(n1,n2,n12)

        n1_abs=sqrt(dot_product(n1,n1))
        n2_abs=sqrt(dot_product(n2,n2))
        R32_abs=sqrt(dot_product(R32,R32))
        n12_abs=sqrt(dot_product(n12,n12))
        
        if (dot_product(n1,n2)/( n1_abs*n2_abs ) >=1.0) then
            BBBB_dihedral=0.0
        else if (dot_product(n1,n2)/( n1_abs*n2_abs ) <=-1.0)then
            BBBB_dihedral=180.0
        else
            BBBB_dihedral=acos(dot_product(n1,n2)/( n1_abs*n2_abs))/3.141592654*180
            
            if(dot_product(R32,n12) > 0.0)then
                BBBB_dihedral=360.0-BBBB_dihedral
            endif
        
        endif

END SUBROUTINE cal_dihedral



SUBROUTINE cross_product ( vector_1,vector_2,vector_out )
IMPLICIT NONE
REAL,INTENT(IN) :: vector_1(3),vector_2(3)
REAL,INTENT(OUT) :: vector_out(3)

        vector_out(1)=vector_1(2)*vector_2(3)-vector_1(3)*vector_2(2)
        vector_out(2)=vector_1(3)*vector_2(1)-vector_1(1)*vector_2(3)
        vector_out(3)=vector_1(1)*vector_2(2)-vector_1(2)*vector_2(1)

END SUBROUTINE cross_product