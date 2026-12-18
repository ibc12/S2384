c    averg.f 
c    run as: averg < fort.13
c    Output: gives x-section for each bin and total 
c            reaction, bu and absorption
c
c    by AMoro 2003

c     Read output file 13 from fresco and calculates
c     Energy weigthed bu cross sections <e-e0>
c     <1/(e-e0)>
      
      program avere
      parameter (nmax=500)
      character*40 heading,input
      integer PEL,EXL,NCHAN,parity,nset,iset
      integer BANDP,BANDT,JP,JT
      real*8 ENEXP(0:nmax),ENEXT(0:nmax),enset(0:nmax)
      real*8 JEXP,JEXT,SIGT,SIGR(0:nmax),JEX,jold
      real*8 sigcum(0:nmax), sigset(0:nmax)
      real*8 ave,avinve,sigtot,sigbs,sigpar
      real*8 zero,BEPROJ
      CHARACTER*1 BLANK,PSIGN(3)
      DATA PSIGN / '-','?','+' /, BLANK / ' ' /, Z / 0D0 /

      zero=0.d0
c       be=2.225d0 
c	be=0.137 !8B->7Be+p
c       be=0.55625
c	be=4.45
      
      
      
      write(*,*)'-----------------------------------------------'
      write(*,*)'Cross sections from fort.13:'
      write(*,*)'-----------------------------------------------'

c      print*,'Input file?'
c      read(5,*) input
c      open(5,file=input,status='old')
c      open(14,file='averg.out',status='unknown')
      
      read(5,*) heading
      read(5,'(3i3,1p,e12.4,0p,f8.4)') PEL,EXL,NCHAN,ENLAB,BEPROJ
      be=beproj
      print*,'- Using binding energy=',be,' MeV'     

      write(*,'(" - Reading states from",i3," partitions" )') NCHAN 
     
      open(15,file='sigbu_e.out',status='unknown')
! For each partition
      do IC=1,NCHAN
        ave=zero
        avinve=zero
        sigtot=zero
        ave2=zero
        sigbs=zero
        iset=0
        nset=1
        read(5,'(2i4)') I,NEX
       	write(*,155) ic,nex
155   format(/,1x,"o PARTITION:",i2,"=> ",i3,' state(s)')
         if (nex.lt.3) then
            write(*,'(10x,a40)') '(nex<3 => skip calculation of widths)';
         endif
c         read(5,'(2(f5.1,i3,f8.4),1p,e12.4)') 
c     X        JEXP,BANDP,ENEXP0,JEXT,BANDT,ENEXT0,SIGT        
!         icont=0 !number of continuum bins <=NEX
         do  IA=1,NEX
         if ((ic.eq.1).and.(ia.eq.1)) then ! elastic channel
     	   read(5,'(2(f5.1,i3,f8.4),1p,e12.4)') 
     X        JEXP,BANDP,ENEXP0,JEXT,BANDT,ENEXT0,SIGT
         goto 50
         endif
c     Excited states
          read(5,'(2(f5.1,i3,f8.4),1p,e12.4)') 
     X           JEXP,BANDP,ENEXP(IA),JEXT,BANDT,ENEXT(IA),SIGR(IA)
                   
!          write(*,*) sigr(ia)
	  if (enexp(ia).lt.0.00001) then !target state
	      enex=enext(ia)
            jex=jext
	      parity=bandt
          else                         !projectile  state
            enex=enexp(ia)
            jex=jexp
	      parity=bandp
	  endif
            
!      if (enex.lt.be) then
!	  write(0,301) ia,iset,ENEX,SIGR(IA)
!301	  format(8x,"#",i3,3x,i3, f8.4,"->",f12.6, "=> bound")
!        sigbs=sigbs+SIGR(IA)
! commented march/15
!               goto 50
!      endif

      iset=iset+1 ! index within this j/pi set
!      write(*,*)'iset=',iset
      if (iset.eq.1)then
	ENEXP(0)=ENEXP0+be
      SIGR(0)=zero
      sigcum(0)=zero
      sigpar=0d0
      enold=enex
      parold=parity
      enset(0)=be
	jold=jex
             
	write(*,122) nset,jex,psign(parity+2)
122   format(/,5x,"Set ",i2,": j/pi=",f4.1,a1)
!          write(*,300) ia,iset,ENEX-be,SIGR(IA)
	nset=nset+1
!     else if ((enex.lt.enold).or.(jold.ne.jex)) then
      else if ((jold.ne.jex).or.(parold.ne.parity).or.
     x         (enex-enold.lt.-1)) then
!        write(*,*)'this belongs to new set',enex
        iset=iset-1
        if (iset>2) then  
        call budist(enset,iset,sigset,sigcum,be)
	  endif             
	  write(*,122) nset,abs(jex),psign(parity+2)
        iset=1    
        nset=nset+1
        sigpar=0
      endif



      enold=enex
      jold=jex
      parold=parity
      enset(iset)=enex
      sigset(iset)=SIGR(IA)
      if (enex.lt.be) then
	  write(0,301) ia,iset,ENEX,SIGR(IA)
301	  format(8x,"#",i3,3x,i3, f8.4,"->",f12.6, "=> bound")
        sigbs=sigbs+SIGR(IA)   
      else
       write(*,300) ia,iset,ENEX,SIGR(IA)
!	   write(*,300) iset,':',ENEX-be,' -> ',SIGR(IA)
300	format(8x,"#",i4,3x,i3, f10.3,"->",f12.6)
      write(95,*) ENEX-be ,' ',SIGR(IA)
      endif
   
      sigtot=sigtot + sigr(IA)
      sigpar=sigpar+sigr(IA)
      sigcum(iset)=sigpar
      ave=ave + ENEX*sigr(IA)
      avinve=avinve + sigr(IA)/ENEX
      ave2=ave2 + sigr(IA)*ENEX**2         
 50   enddo !states within partition

      if (nex>2) then
      call budist(enset,iset,sigset,sigcum,be)
	 
      ave=ave/sigtot
      avinve=avinve/sigtot
      disp=(ave2/sigtot-ave**2)**0.5d0
         

	write(*,*) ' '
      write(*,*) '- Number of states:',nex
      write(*,*) '- Reaction x-section:',sigt,' mb'
      write(*,*) '- Inelastic x-sec to bound states:',sigbs,' mb'
      write(*,*) '- Break-up x-section:',sigtot,' mb'
      write(*,*) '- Absorption x-section:',sigt-sigtot,' mb'
      write(*,*) '- <e>=',ave,' MeV'
      write(*,*) '- <1/e>=',avinve,' MeV-1'
      endif
 100  ENDDO !  partitions
      stop
      end
      


c *** Calculates distribution in energy
      subroutine budist(enex,nset,sigset,sigcum,be)
      parameter (nmax=500)
      real*8  enex(0:nset),sigset(0:nset),sigcum(0:nmax)
      real*8 d1,di,dnex

c     Interpolation for IA=0
c$$$      d1=2.d0*ENEX(1) - 1.5d0*ENEX(0) - 0.5d0*ENEX(2)
c$$$      write(15,50) ENEX(0)-be,sigset(0)/d1,sigcum(0),
c$$$     X	      enex(0)+d1/2.d0 
c$$$      write(18,50) ENEX(0)-be,sigset(0),sigcum(0),
c$$$     X     enex(0)+d1/2.d0 


      d1=2.d0*ENEX(2) - 1.5d0*ENEX(1) - 0.5d0*ENEX(3)
      write(15,50) ENEX(1)-be,sigset(1)/d1,sigcum(1),
     X	      enex(1)+d1/2.d0,d1 
      write(18,50) ENEX(1)-be,sigset(1),sigcum(1),
     X     enex(1)+d1/2.d0 

c     Interpolation for 1<=IA<NEX-1
      do IA=2,nset-1
         di=(ENEX(IA+1)-ENEX(IA-1))/2.d0
         write(15,50) ENEX(IA)-be,sigset(IA)/di,
     X           sigcum(IA),enex(ia)+di/2.d0,di
          write(18,50) ENEX(IA)-be,sigset(IA),

     X           sigcum(IA),enex(ia)+di/2.d0
      enddo
c     Interpolation for IA=NSET
      dnex=-2.d0*ENEX(NSET-1)+1.5d0*ENEX(NSET)+0.5d0*ENEX(NSET-2)
      write(15,50) ENEX(NSET)-be,sigset(NSET)/dnex,
     X        sigcum(NSET),enex(nset)+dnex/2.d0,dnex
      write(18,50) ENEX(NSET)-be,sigset(NSET),
     X        sigcum(NSET),enex(nset)+dnex/2.d0



 50   format(6f12.4)
      sig=0
      do i=1,nset
         sig=sig+sigset(i)
      enddo
      write(*,*) ' => In this set NSET=',NSET,' xsec=',sig
      write(*,*)  '------------------------------------'
      write(15,*) '&'
        write(18,*) '&'
      return
      end







