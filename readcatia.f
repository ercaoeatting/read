      subroutine readcatia(nnod, npatch, xyz, ipat, clength, runname)
      Implicit none
      integer nnod, npatch
      integer i,j
      real xyz(3,*)
      integer*8 ipat(3,*)
      integer clength
      character(len=clength)::runname
      real    temp1,temp2,temp3,temp4
      character*256 tmp_char,tmp_char1,tmp_char2,tmp_char3
      real    r1,r2,r3,sf,xt,yt,zt
      integer,allocatable:: fface(:,:)
      integer arr1_tmp(10)
      integer tmp1,tmp2,tmp3,iNodStr,nnodeq,iPthStr,nspatchq(20)

      open(5, file=runname, status='unknown')
     
      do i=1,11
        read(5,*)
      enddo

      do i=1,nnod
        read(5,1201) tmp_char1,tmp1,tmp2,xt,yt
!        print*,'tmpchar1',tmp_char1
!        print*,'tmp1',tmp1
!        print*,'tmp2',tmp2
!        print*,'xyz',xt,yt
        read(5,1210) tmp_char2,zt
!        print*,'tmpchar2',tmp_char2,zt
!        read(5,*) tmp_char1,tmp1,tmp2,xt,yt
!        read(5,*) tmp_char2,zt

             xyz(1,i)=xt
             xyz(2,i)=yt
             xyz(3,i)=zt 
      enddo
      print*,'xyz node 1', xyz(1,1), xyz(2,1), xyz(3,1)
      print*,'xyz node 16', xyz(1,16), xyz(2,16), xyz(3,16)
      print*,'xyz node 17', xyz(1,17), xyz(2,17), xyz(3,17)

      print*,'xyz nod last', xyz(1, nnod), xyz(2, nnod), xyz(3, nnod)
      print*,'xyz dat read over!'
      do i=1,10
         read(5,*)
      enddo
      !============================================
      !  Read nodes of element
      !============================================
      do i=1,npatch
        read(5,1211) tmp_char1,arr1_tmp(1:5)
        tmp2=arr1_tmp(2)
        ipat(1,i)=arr1_tmp(3)
        ipat(2,i)=arr1_tmp(4)
        ipat(3,i)=arr1_tmp(5)
      end do
      print*,'ipat', ipat(1,npatch), ipat(2,npatch), ipat(3,npatch)
      print*,'ipat read over!'
      close(5)
  
1201  format (1A16,1I8,3E16.9)
!1210  format (1A1,1I7,1E16.9)
1210  format (1A8,1E16.9)
1211  format (1A8,5I8)
1212  format (1A8,6I8)
1202  format (3E20.7)
1203  format (19I8)
1204  format (3I16)
1205  format (9I12)
1206  format (6I12)
1207  format (1I12)
1208  format (4I12)
      end

      subroutine readrdat(maxnode, maxpatch, xyz_global, ipat, 
     & clength, runname)
      Implicit none
      integer maxnode, maxpatch
      integer i,j, kk
      real xyz_global(3,*)
      integer*8 ipat(3,*)
      integer clength
      character(len=clength)::runname
      real    temp1,temp2,temp3,temp4
      character*256 tmp_char,tmp_char1,tmp_char2,tmp_char3, line
      real    r1,r2,r3,sf,xt,yt,zt
      integer,allocatable:: fface(:,:)
      integer arr1_tmp(10), ii
      integer tmp1,tmp2,tmp3,iNodStr,nnodeq,iPthStr,nspatchq(20)
      print*,'maxnode', maxnode, maxpatch
      open(5, file=runname, status='unknown')

      read(5,*) tmp_char1

      do while(trim(tmp_char1) .ne. 'GRID*')
         read(5,*) tmp_char1
      enddo
      backspace(5)

      do ii=1,maxnode
        read(5,3201) tmp_char1,tmp1,tmp2,xt,yt
        read(5,3210) tmp_char2,zt
        xyz_global(1,ii)=xt
        xyz_global(2,ii)=yt
        xyz_global(3,ii)=zt
      enddo
      print*,'file read over! Last node', xt, yt, zt

      kk = 0

      do while (not(eof(5)))
        read(5, '(A)') line
!        print*,'line', line
        if (index(line, 'CTRIA3') > 0) then
            read(line, 3211)  tmp_char1,arr1_tmp(1:5)
        tmp2=arr1_tmp(2)
        kk=kk+1
        ipat(1,kk)=arr1_tmp(3)
        ipat(2,kk)=arr1_tmp(4)
        ipat(3,kk)=arr1_tmp(5)
        endif
      enddo
    
      if(kk .ne. maxpatch) then
         write(*,*)  "ERROR in writing CTRIA3!", kk, maxpatch
         stop
      endif
      print*,'ipat read over!'
      close(5)
3201  format (1A16,1I10,3E16.9)
3210  format (1A10,1E16.9)
3211  format (1A8,I10,I8,3I10)
3212  format (1A8,I10,I8,4I10)
      end


