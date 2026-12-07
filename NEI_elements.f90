module NEI_elements
!====================================================================
! Element list of the NEI model (besides hydrogen, which is always the
! first block: n_levels bound levels + protons).
!
! Settings (setting.txt):
!   nei_elements   comma-separated element symbols, e.g. "he,o"
!   abund_<el>     n_el/n_H, e.g. abund_o (default: from the element's rate
!                  table, sun_photospheric_2007_grevesse; for helium the
!                  setting he_abund, default 0.085)
!   nei_he=1       (older setting) adds helium to the list
! Each element follows all ion stages 1..Z+1 (neutral .. bare nucleus),
! with rates from atomic/<el>_rates.dat (atomic/make_rates.pro, CHIANTI IDL).
!
! Tracer layout (relative index in the NEI state vector, 1-based):
!   hydrogen 1..nh (nh = n_levels+1), element e at el_off(e)..el_off(e)+el_nst(e)-1
!====================================================================
  implicit none
  private
  public :: nei_max_el,nei_elem_list,n_el,el_sym,el_Z,el_mass,el_nst,el_off,el_A,&
       nei_set_abund,nei_abund_setting,nei_setup_elements,nei_n_stages,nei_stage_name

  integer,parameter :: nei_max_el=10
  integer,parameter :: n_known=10
  character(len=2),parameter :: known_sym(n_known)=['he','c ','n ','o ','ne','mg','si','s ','ca','fe']
  integer,parameter :: known_Z(n_known)=[2,6,7,8,10,12,14,16,20,26]
  integer,parameter :: known_mass(n_known)=[4,12,14,16,20,24,28,32,40,56]

  character(len=100),save :: nei_elem_list=''
  integer,save :: n_el=0
  character(len=2),save :: el_sym(nei_max_el)=''
  integer,save :: el_Z(nei_max_el)=0, el_mass(nei_max_el)=0, el_nst(nei_max_el)=0, el_off(nei_max_el)=0
  !! abundance n_el/n_H used by the model (set in NEI_rot initialize_nei)
  double precision,save :: el_A(nei_max_el)=0.d0
  !! abundances given in setting.txt (abund_<el>), <0: not given
  double precision,save :: abund_set(n_known)=-1.d0

contains

  integer function known_index(sym)
    character(len=*),intent(in)::sym
    integer::k
    known_index=0
    do k=1,n_known
       if(trim(adjustl(sym)).eq.trim(known_sym(k))) known_index=k
    enddo
  end function known_index

  !! abund_<sym> from setting.txt
  subroutine nei_set_abund(sym,val)
    character(len=*),intent(in)::sym
    double precision,intent(in)::val
    integer::k
    k=known_index(lower(sym))
    if(k.eq.0) then
       print*,'NEI: unknown element in abund_',trim(sym)
       stop
    endif
    abund_set(k)=val
  end subroutine nei_set_abund

  !! abundance given in setting.txt for element symbol (or -1)
  double precision function nei_abund_setting(sym)
    character(len=*),intent(in)::sym
    integer::k
    k=known_index(sym)
    nei_abund_setting=-1.d0
    if(k.gt.0) nei_abund_setting=abund_set(k)
  end function nei_abund_setting

  !! Build the element list from nei_elem_list (and helium if add_he);
  !! offsets after the nh hydrogen tracers
  subroutine nei_setup_elements(nh,add_he)
    integer,intent(in)::nh
    logical,intent(in)::add_he
    character(len=100)::s
    character(len=8)::tok
    integer::i,k,e,p
    n_el=0
    if(add_he) call add_element('he')
    s=lower(nei_elem_list)
    do while(len_trim(s).gt.0)
       p=index(s,',')
       if(p.eq.0) then
          tok=adjustl(s); s=''
       else
          tok=adjustl(s(1:p-1)); s=s(p+1:)
       endif
       if(len_trim(tok).gt.0 .and. trim(tok).ne.'none') call add_element(trim(tok))
    enddo
    k=nh+1
    do e=1,n_el
       el_off(e)=k
       k=k+el_nst(e)
    enddo
  contains
    subroutine add_element(sym)
      character(len=*),intent(in)::sym
      integer::kk,ee
      kk=known_index(sym)
      if(kk.eq.0) then
         print*,'NEI: unknown element in nei_elements: ',trim(sym)
         stop
      endif
      do ee=1,n_el
         if(el_sym(ee).eq.known_sym(kk)) return     !already in the list
      enddo
      if(n_el.ge.nei_max_el) then
         print*,'NEI: too many elements (max',nei_max_el,')'
         stop
      endif
      n_el=n_el+1
      el_sym(n_el)=known_sym(kk)
      el_Z(n_el)=known_Z(kk)
      el_mass(n_el)=known_mass(kk)
      el_nst(n_el)=known_Z(kk)+1
    end subroutine add_element
  end subroutine nei_setup_elements

  !! total number of ion stages of all elements
  integer function nei_n_stages()
    nei_n_stages=sum(el_nst(1:n_el))
  end function nei_n_stages

  !! output name of stage j (1 = neutral) of element e, e.g. 'he1', 'o9'
  function nei_stage_name(e,j) result(name)
    integer,intent(in)::e,j
    character(len=8)::name
    write(name,'(a,i0)') trim(el_sym(e)),j
  end function nei_stage_name

  function lower(s) result(r)
    character(len=*),intent(in)::s
    character(len=len(s))::r
    integer::i,c
    r=s
    do i=1,len(s)
       c=ichar(s(i:i))
       if(c.ge.65 .and. c.le.90) r(i:i)=char(c+32)
    enddo
  end function lower

end module NEI_elements
