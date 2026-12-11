program FALCON

 use MPI
 use WorldBuilder
 use netcdf

 implicit none

 include 'dmumps_struc.h'

 interface
   subroutine parametri(t_final,v_sx_x,v_dx_x,v_t_x,v_b_x,Rhoref,Cpref,Diff,Viscref,alpharef,thick_BC_sx,thick_BC_dx,&
   transition_BC_sx,transition_BC_dx,OUT_FILE_tm,H2O_0,H2O_wet,kappa_melt,gamma,chi,lambda,DH2O,A1,A2,A3,x_t,y_t,tol_melt,&
   Hl,e0,e1,e0v,e1v,rw,OH_0,alpham_dl,alpham_df,esp_m,esp_n,OUT_DIR,kappa_f,kappa_fsed,kappa_d,kappa_dsed,tol,rtau,pi,teta,&
   eps,Cn,tolV,Gy,Rgas,PF,phase_changes,idratazione,power_law,erosione,melting,equilib,OUT_VEL,OUT_TIME,OUT_TYPE,OUT_FILE_nb,&
   OUT_FILE_nl,ndof,ndofT,ngauss,ngaussP,it_max,ip_max,marc_min,marc_max,dx,file_marc,file_grid,media,vel_corr,OUT_FILE_nl_vtu,&
   OUT_FILE_nl_it,runge_4,OUT_FILE_final_distribution,g_coeff,gsed_coeff,p_coeff,sealevel,poro_s,poro_sh,zporo_s,zporo_sh,ratio,&
   L_coeff,kappa_s,kappa_sh,NEW_FILE_GRID,NEW_FILE_MARKERS,MARKERS_DISTRIBUTION,MARKERS_CONSTANT,init_num_mat,marc_elem,left_v,&
   right_v,top_v,bottom_v,left_T,right_T,top_T,bottom_T,LAYER_X,LAYER_Y,thick_x,thick_y,n_elem_x,n_elem_y,WEAK_SEED,WEAK_TYPE,&
   WEAK_POS_X,WEAK_POS_Y,WEAK_DIM_X,WEAK_DIM_Y,THICK_AIR,file_world,WEAK_NUMBER,ph_maps_M,ph_maps_UC,ph_maps_LC,ph_maps_O,&
   ph_maps_S,ph_maps_Sp,courant_number,time_step,check_markers,eff_average,t_initial,shear,adiabatic,solver_T,layer_T,T_top,T_bot,&
   y_top,y_bot,radio,cond,parabolic_T,markers_out,lagrangian_grid,dim_x_lg,dim_y_lg,old_lgrid,lgrid,serpentine,Press_0,H2O_serp,&
   ocean,weak_plastic,xmin_lg,xmax_lg,ymin_lg,ymax_lg,max_time_step,healing,healing_rate,thermal_act,OUT_MODEL,OUT_PHASE,&
   DIR_ph_changes,H2O_ocean,delta_water,melt_ext,penalty,element_type,tolM,iterM,pre_cond,norm_press_volume,air_layer,Temp_top,&
   Temp_bottom,v_sx_y,v_dx_y,v_t_y,v_b_y,min_time_step,random,directory_random,file_random,weak_random,UCC_random,LCC_random,&
   Mantle_random,Sed_random,Serp_random,UOC_random,loc_random,relaxation,radio_exp,y_hr,v_dep,v_in_sx,v_in_dx,theta_stab)
   logical, intent(out) :: phase_changes,idratazione,power_law,erosione,melting,equilib,OUT_VEL,OUT_TIME,OUT_TYPE,OUT_FILE_nl,&
   OUT_FILE_nl_vtu,OUT_FILE_nl_it,vel_corr,runge_4,OUT_FILE_final_distribution,NEW_FILE_GRID,NEW_FILE_MARKERS,MARKERS_CONSTANT,&
   left_T,right_T,top_T,bottom_T,WEAK_SEED,courant_number,check_markers,eff_average,shear,adiabatic,solver_T,parabolic_T,&
   markers_out,lagrangian_grid,old_lgrid,serpentine,ocean,weak_plastic,healing,penalty,pre_cond,norm_press_volume,air_layer,random,&
   radio_exp,v_dep
   character(len=*), intent(out) :: file_marc,file_grid,media,OUT_DIR,file_world,ph_maps_M,ph_maps_UC,ph_maps_LC,&
   ph_maps_O,ph_maps_S,ph_maps_Sp,lgrid,OUT_MODEL,OUT_PHASE,DIR_ph_changes,directory_random,file_random,weak_random,UCC_random,&
   LCC_random,Mantle_random,Sed_random,Serp_random,UOC_random,loc_random
   integer, intent(out) :: ndof,ndofT,ngauss,ngaussP,it_max,ip_max,marc_min,marc_max,dx,OUT_FILE_nb,init_num_mat,marc_elem,&
   left_v,right_v,top_v,bottom_v,MARKERS_DISTRIBUTION,LAYER_X,LAYER_Y,WEAK_NUMBER,WEAK_TYPE,layer_T,element_type,iterM,relaxation
   double precision, intent(out) :: t_final,v_sx_x,v_dx_x,v_t_x,v_b_x,Rhoref,Diff,Viscref,alpharef,Cpref,thick_BC_sx,thick_BC_dx,&
   H2O_serp,transition_BC_sx,transition_BC_dx,OUT_FILE_tm,H2O_0,H2O_wet,kappa_melt,gamma,chi,lambda,DH2O,A1,A2,A3,x_t,y_t,tol_melt,&
   Hl,e0,e1,e0v,e1v,rw,OH_0,alpham_dl,alpham_df,esp_m,esp_n,kappa_f,kappa_fsed,kappa_d,kappa_dsed,tol,rtau,pi,teta,eps,Cn,tolV,Gy,&
   Rgas,PF,g_coeff,gsed_coeff,p_coeff,sealevel,poro_s,poro_sh,zporo_s,zporo_sh,ratio,L_coeff,kappa_s,kappa_sh,THICK_AIR,time_step,&
   t_initial,dim_x_lg,dim_y_lg,Press_0,xmin_lg,xmax_lg,ymin_lg,ymax_lg,max_time_step,healing_rate,thermal_act,H2O_ocean,&
   delta_water,melt_ext,tolM,Temp_top,Temp_bottom,v_sx_y,v_dx_y,v_t_y,v_b_y,min_time_step,y_hr,v_in_sx,v_in_dx,theta_stab
   integer, dimension(:), allocatable :: n_elem_x,n_elem_y
   double precision, dimension(:), allocatable :: thick_x,thick_y,WEAK_POS_X,WEAK_POS_Y,WEAK_DIM_X,WEAK_DIM_Y,T_top,T_bot,y_top,&
   y_bot,radio,cond
   end subroutine parametri
 end interface

 interface
   subroutine proprieta(i,num_mat,materiale,Tref_M,Rho_M,Visc_M,alpha_M,Cp_M,Hr_M,Kc_M,ndisl,Ea,Va,coeffA,grain_m,grain_p,Eadf,&
   Vadf,coeffAdf,teta_fr_0,Cohe_0,teta_fr_inf,Cohe_inf,Ws,diffusion,rheology,f_scale,Visc_min,Visc_max,peierls,Ea_pe,ndisl_pe,&
   Va_pe,coeffA_pe,uniaxial)
   integer, intent(out) :: num_mat,i
   character(len=*), dimension(:), allocatable, intent(out) :: materiale
   logical, dimension(:), allocatable, intent(out) :: diffusion,peierls,uniaxial
   integer, dimension(:), allocatable, intent(out) :: rheology
   double precision, dimension(:), allocatable, intent(out) :: Tref_M,Rho_M,Visc_M,alpha_M,Cp_M,Hr_M,Kc_M,ndisl,Ea,Va,&
   coeffA,Eadf,Vadf,coeffAdf,teta_fr_0,Cohe_0,teta_fr_inf,Cohe_inf,Ws,f_scale,Visc_min,Visc_max,Ea_pe,ndisl_pe,Va_pe,coeffA_pe,&
   grain_m,grain_p
   end subroutine proprieta
 end interface

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     1 - VARIABLES DECLARATION
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 logical :: phase_changes,idratazione,free_surface,power_law,erosione,melting,equilib,OUT_VEL,OUT_TIME,OUT_TYPE,OUT_FILE_nl,&
 vel_corr,OUT_FILE_nl_vtu,OUT_FILE_nl_it,runge,final_distribution,NEW_FILE_GRID,NEW_FILE_MARKERS,MARKERS_CONSTANT,left_T,right_T,&
 top_T,bottom_T,weak_seed,courant_number,check_markers,eff_average,shear,adiabatic,solver_T,parabolic_T,markers_out,&
 lagrangian_grid,old_lgrid,serpentine,ocean,weak_plastic,healing,penalty,pre_cond,norm_press_volume,air_layer,norm_press,open,&
 random,radio_exp,v_dep

 character(len=150) :: file_marc,file_grid,media,OUT_DIR,file_world,ph_maps_M,ph_maps_UC,ph_maps_LC,ph_maps_O,ph_maps_S,ph_maps_Sp,&
 lgrid,OUT_MODEL,OUT_PHASE,DIR_ph_changes,directory_random,file_random,weak_random,UCC_random,LCC_random,Mantle_random,Sed_random,&
 Serp_random,UOC_random,loc_random,filename

 integer :: i,j,k,indice,nodi,elementi,marcatori,ig,it,nt,ip,marcatoritot,ic,ikl,ilg,ill,indof1,indof2,ine1,ine2,nodi_x,nodi_y,&
 elem_x,elem_y,nproc,iproc,counter,chain,colonna,t_oc,t_mantle,t_serp,t_air,t_sed,t_wet,ierr,t_mantleM,t_cont,ic_max,ic_min,&
 elem_x1,elem_x2,elem_x3,em,ndof,ndofT,ngauss,ngaussP,nodi_elem,it_max,ip_max,marc_min,marc_max,dx,num_mat,OUT_FILE_nb,riga,&
 nl_out,init_num_mat,marc_elem,left_v,right_v,top_v,bottom_v,MARKERS_DISTRIBUTION,LAYER_X,LAYER_Y,WEAK_NUMBER,weak_type,marc_in,&
 marc_agg,layer_T,elem_x_lg,elem_y_lg,nodi_lg,elem_lg,t_lmantle,numarg,nodi_elemP,nodiP,ip_min,iterM,element_type,NZ,n_press,&
 nodi_P,relaxation,ph_points_M_T,ph_points_M_P,ph_points_UC_T,ph_points_UC_P,ph_points_LC_T,ph_points_LC_P,ph_points_O_T,&
 ph_points_O_P,ph_points_S_T,ph_points_S_P,ph_points_Sp_T,ph_points_Sp_P,ncid,dimid

 double precision :: altezza,larghezza,Tgauss,Veltot,x_max,x_min,y_max,y_min,var_grid,dvolu,norm_dP,norm_P,dt,dt0,tempo,D_mu(3,3),&
 D_l(3,3),Ra,Rc,tau1,tau2,tau3,tau,h0,t0,v0,DTemp,thick_BC_sx,thick_BC_dx,transition_BC_sx,transition_BC_dx,Kcref,Href,delta_chain,&
 t1,t2,Cp_marc,Rho_marc,Rho_marcC,alpha_marc,Rho_melt,Cp_melt,alpha_melt,norm_res,norm_r0,norm_vel,norm_dvel,t_final,v_sx_x,v_dx_x,&
 v_t_x,v_b_x,Ts,Tb,Tref,Rhoref,Cpref,Diff,Viscref,alpharef,OUT_FILE_tm,H2O_0,H2O_wet,kappa_melt,gamma,chi,lambda,DH2O,A1,A2,A3,x_t,&
 y_t,melt_ext,tol_melt,Hl,e0,e1,e0v,e1v,rw,OH_0,alpham_dl,alpham_df,esp_m,esp_n,kappa_f,kappa_d,tol,rtau,pi,teta,eps,Cn,tolV,Gy,&
 Rgas,PF,g_coeff,gsed_coeff,p_coeff,sealevel,poro_s,poro_sh,zporo_s,zporo_sh,ratio,L_coeff,kappa_s,kappa_sh,kappa_fsed,kappa_dsed,&
 Diss,e2rdm,thick_air,time_step,t_initial,dim_x_lg,dim_y_lg,Press_0,H2O_serp,weak,e0w,e1w,xmin_lg,xmax_lg,ymin_lg,ymax_lg,&
 max_time_step,healing_rate,thermal_act,H2O_ocean,delta_water,tolM,xg,yg,visc_g,rho_g,drho_g,Temp_top,Temp_bottom,v_sx_y,v_dx_y,&
 v_t_y,v_b_y,min_time_step,y_hr,v_in_sx,v_in_dx,maxTph_M,maxPph_M,minTph_M,minPph_M,maxTph_UC,maxPph_UC,minTph_UC,minPph_UC,&
 maxTph_LC,maxPph_LC,minTph_LC,minPph_LC,maxTph_O,maxPph_O,minTph_O,minPph_O,maxTph_S,maxPph_S,minTph_S,minPph_S,maxTph_Sp,&
 maxPph_Sp,minTph_Sp,minPph_Sp,norm_rho,norm_drho,tol_rho,theta_stab,thetam_rad

 logical, dimension(:), allocatable :: BC_fix,BC_fixT,diffusion,inside,peierls,uniaxial,sed_layer,melt_oc
 character(len=50), dimension(:), allocatable ::materiale
 integer, dimension(:), allocatable :: type_marc,n_marc,C,elem_marc,nmin,nmax,VV,rheology,n_elem_x,n_elem_y,mark_elem_var,n_marc_a,&
 type_marc_a,elem_marc_a,n_marc_tmp,type_marc_tmp,elem_marc_tmp,type_elem,def_elem,em_lg,colonna_marc,colonna_marc_a,&
 colonna_marc_tmp,RWPTR,COLIND,VV_tmp,VV_a

 double precision, dimension(:), allocatable :: x,y,x_elem,y_elem,x_marc,y_marc,xmax_elem,ymax_elem,delta_x,delta_y,Rho,DRho,RhoC,&
 Visc,Vx,Vy,Load,exx,eyy,exy,P_elem,P_tot,P_node,div,Cp,alpha,Temp,BC_valT,Telem,Hs,s2,e2t_ist,Pmarc,Tmarc,xmin_elem,ymin_elem,&
 Dens,BC_val,Hr,Kc,Hd,Vy_elem,x_chain,y_chain,y_temp,W_e,W_b,Wmax_b,W_f,melt_fraction,W_m,res_loc,res,Vel_old,Vel,Pmarc_lito,Plito,&
 Plito_nodi,Rho_M,Cp_M,alpha_M,Visc_M,Hr_M,Kc_M,ndisl,Ea,Va,coeffA,Eadf,Vadf,coeffAdf,teta_fr_0,Cohe_0,Tref_M,N,f_scale,grain_m,&
 grain_p,dpress_elem,p_elem_old,ptot_old,flux_sx,flux_dx,Load_g,Load_noBC,Visc_vp,teta_fr_inf,Cohe_inf,Ws,thick_x,thick_y,&
 weak_pos_x,weak_pos_y,weak_dim_x,weak_dim_y,x_marc_a,y_marc_a,W_b_a,W_m_a,melt_fraction_a,W_f_a,x_marc_tmp,y_marc_tmp,W_b_tmp,&
 W_f_tmp,W_m_tmp,melt_fraction_tmp,T_top,T_bot,y_top,y_bot,radio,cond,q_x,q_y,teta_elem,cohe_elem,eps1_p_elem,eps1_v_elem,x_lg,&
 y_lg,Visc_min,Visc_max,melt_elem,Ea_pe,ndisl_pe,Va_pe,coeffA_pe,w_b_elem,LoadP,LoadP_g,GT,K_d,shape,Np,P_sol,p_initial,&
 p_initial_n,p_oc,depth,depth_tmp,depth_a,theta_rad,theta_deg,dirx,diry,e_1,e_2,Einc,e2_elem,theta_mark,theta_visc,theta_plast,&
 theta_p_elem,theta_v_elem,theta_r_v,theta_r_p,eps1_v,eps2_v,eps1_p,eps2_p,eps_v,eps_p,eps2_p_elem,eps2_v_elem,epsv_tmp,epsv_a,&
 epsp_tmp,epsp_a,exx_nodi,eyy_nodi,exy_nodi,theta_rv_elem,theta_rp_elem,spin,spin_elem

 integer, dimension(:,:), allocatable :: connessioni,marc_in_elem,conn_lg,connessioniP
 double precision, dimension(:,:), allocatable :: K_loc,K_Mc,K_K,Vel1,dC,B,N1,NTT,Vel_res,G_loc,Npm,rho_ph_M,cp_ph_M,&
 alpha_ph_M,rho_ph_UC,cp_ph_UC,alpha_ph_UC,rho_ph_LC,cp_ph_LC,alpha_ph_LC,rho_ph_O,cp_ph_O,alpha_ph_O,rho_ph_S,cp_ph_S,alpha_ph_S,&
 rho_ph_Sp,cp_ph_Sp,alpha_ph_Sp

 Double precision, dimension(:,:,:), allocatable :: L_marc,F_v,F_p,F_v_tmp,F_p_tmp,F_v_a,F_p_a,L_nodi,L_marc_tmp,L_marc_a
 type(dmumps_struc)idV,idT

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     2 - INITIALIZATION MUMPS VECTORS
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 call mpi_init(ierr)
 call mpi_comm_size(MPI_COMM_WORLD,nproc,ierr)
 call mpi_comm_rank(MPI_COMM_WORLD,iproc,ierr)

 idV%COMM=MPI_COMM_WORLD
 idV%SYM=1
 idV%par=1
 idV%JOB=-1
 call DMUMPS(idV)

 idT%COMM=MPI_COMM_WORLD
 idT%SYM=0
 idT%par=1
 idT%JOB=-1
 call DMUMPS(idT)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     3 - SYSTEM PARAMETERS
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 if(iproc.eq.0)then
   print *,'****************************************************************************************'
   print *,'------------------------------------- START PROGRAM ------------------------------------'
   print *,'****************************************************************************************'
 endif

 call parametri(t_final,v_sx_x,v_dx_x,v_t_x,v_b_x,Rhoref,Cpref,Diff,Viscref,alpharef,thick_BC_sx,thick_BC_dx,transition_BC_sx,&
      transition_BC_dx,OUT_FILE_tm,H2O_0,H2O_wet,kappa_melt,gamma,chi,lambda,DH2O,A1,A2,A3,x_t,y_t,tol_melt,Hl,e0,e1,e0v,e1v,rw,&
      OH_0,alpham_dl,alpham_df,esp_m,esp_n,OUT_DIR,kappa_f,kappa_fsed,kappa_d,kappa_dsed,tol,rtau,pi,teta,eps,Cn,tolV,Gy,Rgas,PF,&
      phase_changes,idratazione,power_law,erosione,melting,equilib,OUT_VEL,OUT_TIME,OUT_TYPE,OUT_FILE_nb,OUT_FILE_nl,ndof,ndofT,&
      ngauss,ngaussP,it_max,ip_max,marc_min,marc_max,dx,file_marc,file_grid,media,vel_corr,OUT_FILE_nl_vtu,OUT_FILE_nl_it,runge,&
      final_distribution,g_coeff,gsed_coeff,p_coeff,sealevel,poro_s,poro_sh,zporo_s,zporo_sh,ratio,L_coeff,kappa_s,kappa_sh,&
      NEW_FILE_GRID,NEW_FILE_MARKERS,MARKERS_DISTRIBUTION,MARKERS_CONSTANT,init_num_mat,marc_elem,left_v,right_v,top_v,bottom_v,&
      left_T,right_T,top_T,bottom_T,LAYER_X,LAYER_Y,thick_x,thick_y,n_elem_x,n_elem_y,WEAK_SEED,WEAK_TYPE,WEAK_POS_X,WEAK_POS_Y,&
      WEAK_DIM_X,WEAK_DIM_Y,THICK_AIR,file_world,WEAK_NUMBER,ph_maps_M,ph_maps_UC,ph_maps_LC,ph_maps_O,ph_maps_S,ph_maps_Sp,&
      courant_number,time_step,check_markers,eff_average,t_initial,shear,adiabatic,solver_T,layer_T,T_top,T_bot,y_top,y_bot,radio,&
      cond,parabolic_T,markers_out,lagrangian_grid,dim_x_lg,dim_y_lg,old_lgrid,lgrid,serpentine,Press_0,H2O_serp,ocean,&
      weak_plastic,xmin_lg,xmax_lg,ymin_lg,ymax_lg,max_time_step,healing,healing_rate,thermal_act,OUT_MODEL,OUT_PHASE,&
      DIR_ph_changes,H2O_ocean,delta_water,melt_ext,penalty,element_type,tolM,iterM,pre_cond,norm_press_volume,air_layer,Temp_top,&
      Temp_bottom,v_sx_y,v_dx_y,v_t_y,v_b_y,min_time_step,random,directory_random,file_random,weak_random,UCC_random,LCC_random,&
      Mantle_random,Sed_random,Serp_random,UOC_random,loc_random,relaxation,radio_exp,y_hr,v_dep,v_in_sx,v_in_dx,theta_stab)

 if(equilib)then
   top_v=1; bottom_v=2; right_v=2; left_v=2
 endif
 if(top_v.eq.1)free_surface=.true.
 norm_press=.false.; open=.false.
 if(top_v.ne.1.and.bottom_v.ne.1.and.right_v.ne.1.and.left_v.ne.1)norm_press=.true.
 if(top_v.eq.1.or.bottom_v.eq.1.or.right_v.eq.1.or.left_v.eq.1.or.&
    top_v.eq.5.or.bottom_v.eq.5.or.right_v.eq.5.or.left_v.eq.5)open=.true.
 if(element_type.eq.1)then
   nodi_elem=4; nodi_elemP=1; n_press=nodi_elem
 elseif(element_type.eq.2)then
   nodi_elem=5; nodi_elemP=4; n_press=nodi_elemP
   penalty=.false.
 elseif(element_type.eq.3)then
   nodi_elem=8; nodi_elemP=4; n_press=nodi_elemP
   penalty=.false.
 endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     4 - MATERIAL PROPERTIES
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 if(iproc.eq.0)then
   call proprieta(i,num_mat,materiale,Tref_M,Rho_M,Visc_M,alpha_M,Cp_M,Hr_M,Kc_M,ndisl,Ea,Va,coeffA,grain_m,grain_p,Eadf,Vadf,&
        coeffAdf,teta_fr_0,Cohe_0,teta_fr_inf,Cohe_inf,Ws,diffusion,rheology,f_scale,Visc_min,Visc_max,peierls,Ea_pe,ndisl_pe,&
        Va_pe,coeffA_pe,uniaxial)
   do i=1,num_mat
     if(materiale(i).eq.'air')then
       t_air=i
     elseif(materiale(i).eq.'upper continental crust')then
       t_cont=i
     elseif(materiale(i).eq.'upper oceanic crust')then
       t_oc=i
     elseif(materiale(i).eq.'lithospheric mantle')then
       t_mantle=i
     elseif(materiale(i).eq.'asthenospheric mantle')then
       t_lmantle=i
     elseif(materiale(i).eq.'sediments')then
       t_sed=i
     elseif(materiale(i).eq.'serpentine')then
       t_serp=i
     elseif(materiale(i).eq.'melt')then
       t_mantleM=i
     elseif(materiale(i).eq.'wet mantle')then
       t_wet=i
     endif
   enddo

   call system('mkdir -p '//TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'//TRIM(OUT_PHASE))
   call system('mkdir -p '//TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'//TRIM(OUT_PHASE)//'/Solution')
   call system('mkdir -p '//TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'//TRIM(OUT_PHASE)//'/Solution/Solution_nc')
   call system('mkdir -p '//TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'//TRIM(OUT_PHASE)//'/Solution/Solution_vtu')
   if(markers_out)call system('mkdir -p '//TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'//TRIM(OUT_PHASE)//'/Solution/Markers_nc')
   if(lagrangian_grid)call system('mkdir -p '//TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'//TRIM(OUT_PHASE)//'/Grid')

   if(numarg.gt.0)then
     call system('mv -f "changed_parameters.txt" '//TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'//TRIM(OUT_PHASE)//&
                 '/changed_parameters.txt')
   else
     call system('cp -f "parametri.f90" '//TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'//TRIM(OUT_PHASE)//'/parametri_ref.f90')
     call system('cp -f "proprieta.f90" '//TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'//TRIM(OUT_PHASE)//'/proprieta_ref.f90')
     call system('cp -f '//TRIM(file_world)//' '//TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'//TRIM(OUT_PHASE)//'/'//TRIM(file_world))
   endif

   if(random)call parametri_random(e0,e1,Rho_M,Kc_M,Hr_M,Ea,Va,ndisl,coeffA,Eadf,Vadf,coeffAdf,Cohe_0,teta_fr_0,num_mat,materiale,&
                  directory_random,weak_random,file_random,UCC_random,LCC_random,Mantle_random,Sed_random,Serp_random,UOC_random,&
                  loc_random,OUT_DIR,OUT_MODEL,OUT_PHASE)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     5 - READ GRID FILES AND INITIAL TEMPERATURE
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   if(phase_changes)then
     print *,''
     print *,'Reading phase changes files...'
     call Files_phase_changes(ph_maps_M,DIR_ph_changes,ph_points_M_P,ph_points_M_T,rho_ph_M,cp_ph_M,alpha_ph_M,&
          maxTph_M,maxPph_M,minTph_M,minPph_M)
     call Files_phase_changes(ph_maps_UC,DIR_ph_changes,ph_points_UC_P,ph_points_UC_T,rho_ph_UC,cp_ph_UC,alpha_ph_UC,&
          maxTph_UC,maxPph_UC,minTph_UC,minPph_UC)
     call Files_phase_changes(ph_maps_LC,DIR_ph_changes,ph_points_LC_P,ph_points_LC_T,rho_ph_LC,cp_ph_LC,alpha_ph_LC,&
          maxTph_LC,maxPph_LC,minTph_LC,minPph_LC)
     call Files_phase_changes(ph_maps_O,DIR_ph_changes,ph_points_O_P,ph_points_O_T,rho_ph_O,cp_ph_O,alpha_ph_O,&
          maxTph_O,maxPph_O,minTph_O,minPph_O)
     call Files_phase_changes(ph_maps_S,DIR_ph_changes,ph_points_S_P,ph_points_S_T,rho_ph_S,cp_ph_S,alpha_ph_S,&
          maxTph_S,maxPph_S,minTph_S,minPph_S)
     call Files_phase_changes(ph_maps_Sp,DIR_ph_changes,ph_points_Sp_P,ph_points_Sp_T,rho_ph_Sp,cp_ph_Sp,alpha_ph_Sp,&
          maxTph_Sp,maxPph_Sp,minTph_Sp,minPph_Sp)
   endif

   if(.not.NEW_FILE_GRID)then
     deallocate(n_elem_x,n_elem_y,thick_x,thick_y)
     ierr=nf90_open(file_grid,NF90_NOWRITE,ncid);call check(ierr)
     ierr=nf90_inq_dimid(ncid,"Layer_X",dimid);call check(ierr)
     ierr=nf90_inquire_dimension(ncid,dimid,len=layer_x);call check(ierr)
     ierr=nf90_inq_dimid(ncid,"Layer_Y",dimid);call check(ierr)
     ierr=nf90_inquire_dimension(ncid,dimid,len=layer_y);call check(ierr)
     allocate(n_elem_x(layer_x),n_elem_y(layer_y),thick_x(layer_x),thick_y(layer_y))
     call Read_grid_pre_allocation(file_grid,layer_x,layer_y,n_elem_x,n_elem_y,thick_x,thick_y)
   endif
   elem_x=SUM(n_elem_x); elem_y=SUM(n_elem_y); elementi=elem_x*elem_y
   if(element_type.eq.1)then
     nodi_x=elem_x+1; nodi_y=elem_y+1; nodi=nodi_x*nodi_y; nodi_P=nodi
   elseif(element_type.eq.2)then
     nodi_x=elem_x+1; nodi_y=elem_y+1; nodi=(nodi_x*nodi_y)+elementi; nodi_P=nodi-elementi
   elseif(element_type.eq.3)then
     nodi_x=2*elem_x+1; nodi_y=2*elem_y+1; nodi=nodi_x*nodi_y; nodi_P=(elem_x+1)*(elem_y+1)
   endif
   allocate(x_elem(elementi),y_elem(elementi),xmax_elem(elementi),ymax_elem(elementi),xmin_elem(elementi),ymin_elem(elementi),&
            delta_x(elementi),delta_y(elementi),C(elementi),nmin(elementi),nmax(elementi),Visc(elementi),Hr(elementi),Kc(elementi),&
            W_e(elementi),Rho(elementi),RhoC(elementi),Cp(elementi),alpha(elementi),Hs(elementi),Hd(elementi),Vy_elem(elementi),&
            q_x(elementi),q_y(elementi),eps1_p_elem(elementi),eps1_v_elem(elementi),melt_elem(elementi),sed_layer(elem_x),&
            w_b_elem(elementi),mark_elem_var(elementi),p_initial(elementi),Telem(elementi),type_elem(elementi),def_elem(elementi),&
            DRho(elementi),exx(elementi),eyy(elementi),exy(elementi),s2(elementi),Plito(elementi),dpress_elem(elementi),&
            p_elem_old(elementi),teta_elem(elementi),cohe_elem(elementi),theta_rad(elementi),theta_deg(elementi),dirx(elementi),&
            diry(elementi),e_1(elementi),e_2(elementi),Einc(elementi),e2_elem(elementi),theta_p_elem(elementi),spin_elem(elementi),&
            theta_v_elem(elementi),eps2_p_elem(elementi),eps2_v_elem(elementi),theta_rv_elem(elementi),theta_rp_elem(elementi))
   allocate(melt_oc(elem_x),p_oc(elem_x),y_temp(elem_x),flux_sx(elem_y),flux_dx(elem_y))
   allocate(connessioni(elementi,nodi_elem),connessioniP(elementi,nodi_elemP))
   allocate(x(nodi),y(nodi),Temp(nodi),p_initial_n(nodi),exx_nodi(nodi),eyy_nodi(nodi),exy_nodi(nodi),L_nodi(nodi,ndof,ndof))
   allocate(BC_val(nodi*ndof),BC_fix(nodi*ndof),BC_valT(nodi*ndofT),BC_fixT(nodi*ndofT))
   allocate(N(nodi_elem),Np(nodi_elemP),dC(nodi_elem,ndof),B(3,nodi_elem*ndof),Npm(3,nodi_elemP),shape(n_press))

   if(NEW_FILE_GRID)then
     print *,''
     print *,'Creating grid vectors and file...'
     call Create_grid(layer_x,layer_y,n_elem_x,n_elem_y,thick_x,thick_y,file_world,thick_air,Gy,element_type,x,y,nodi,&
          elementi,nodi_x,nodi_y,elem_x,elem_y,Temp,connessioni,nodi_elem)
     call Write_grid(file_grid,layer_x,layer_y,nodi,elementi,nodi_elem,n_elem_x,n_elem_y,connessioni,thick_x,thick_y,Temp,x,y)
   else
     print *,''
     print *,'Reading grid from file...'
     call Read_grid_post_allocation(file_grid,nodi,elementi,nodi_elem,connessioni,Temp,x,y)
   endif

   type_elem=1; def_elem=1
   do i=1,nodi
     if(parabolic_T)then
       do j=1,layer_T
         if(y(i).ge.y_bot(j).and.y(i).le.y_top(j))Temp(i)=Temp(i)-((radio(j)/(2.d0*cond(j)))*(y(i)**2-y_bot(j)**2))+&
                                                                  ((radio(j)/(2.d0*cond(j)))*(y_top(j)+y_bot(j))*(y(i)-y_bot(j)))
       enddo
     endif
   enddo
   do i=1,elementi
     xmax_elem(i)=maxval(x(connessioni(i,:))); xmin_elem(i)=minval(x(connessioni(i,:)))
     ymax_elem(i)=maxval(y(connessioni(i,:))); ymin_elem(i)=minval(y(connessioni(i,:)))
     delta_x(i)=dabs(xmax_elem(i)-xmin_elem(i))
     delta_y(i)=dabs((y(connessioni(i,4))-y(connessioni(i,1)))+(y(connessioni(i,3))-y(connessioni(i,2))))/2.d0
     if(NEW_FILE_MARKERS)then
       if(MARKERS_CONSTANT)then
         mark_elem_var(i)=marc_elem
       else
         mark_elem_var(i)=INT(marc_elem*(delta_x(i)/minval(delta_x))*(delta_y(i)/minval(delta_y)))
       endif
     endif
     if(MARKERS_CONSTANT)then
       nmin(i)=marc_min; nmax(i)=marc_max
     else
       nmin(i)=INT(marc_min*(delta_x(i)/minval(delta_x))*(delta_y(i)/minval(delta_y)))
       nmax(i)=INT(marc_max*(delta_x(i)/minval(delta_x))*(delta_y(i)/minval(delta_y)))
     endif
     if(element_type.eq.1)then
       nodiP=elementi; connessioniP(i,1)=i
     elseif(element_type.eq.2)then
       nodiP=nodi-elementi; connessioniP(i,:)=connessioni(i,1:nodi_elemP)
     elseif(element_type.eq.3)then
       nodiP=(elem_x+1)*(elem_y+1); connessioniP(i,:)=connessioni(i,1:nodi_elemP)
     endif
   enddo

   if(top_T)Temp(nodi-nodi_x+1:nodi)=Temp_top
   if(bottom_T)Temp(1:nodi_x)=Temp_bottom
   Ts=minval(Temp); Tb=maxval(Temp); Tref=Tb
   if(Tb.eq.Ts)Tb=Ts+1.d0
   Temp=Temp/(Tb-Ts)
   Hs=0.d0; Hd=0.d0
   x_max=maxval(x); x_min=minval(x)
   y_max=maxval(y); y_min=minval(y)
   larghezza=dabs(x_max-x_min); altezza=dabs(y_max-y_min)

   print 1003,larghezza/1.d03
   print 1004,altezza/1.d03
   print 1001,nodi
   print 1002,elementi
   if(lagrangian_grid)then
     elem_x_lg=INT(dabs(xmax_lg-xmin_lg))/dim_x_lg; elem_y_lg=INT(dabs(ymax_lg-ymin_lg))/dim_y_lg
     nodi_lg=(elem_x_lg+1)*(elem_y_lg+1); elem_lg=elem_x_lg*elem_y_lg
     allocate(x_lg(nodi_lg),y_lg(nodi_lg),conn_lg(elem_lg,4),em_lg(nodi_lg))
     if(.not.old_lgrid)then
       call Create_lgrid(dim_x_lg,dim_y_lg,x_lg,y_lg,elem_x_lg,elem_y_lg,nodi_lg,elem_lg,conn_lg,xmin_lg,ymin_lg)
     else
       call Read_lgrid(x_lg,y_lg,nodi_lg,elem_lg,conn_lg,lgrid)
     endif
   endif
   allocate(RWPTR(nodiP+1),Plito_nodi(nodi_P))
   call G_matrix(element_type,ndof,elementi,connessioni,connessioniP,nodiP,nodi_elem,nodi_elemP,nodi_x,nodi_y,COLIND,RWPTR,NZ)
 endif

 if(nproc.gt.1)then
   call mpi_bcast(altezza,1,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)
   call mpi_bcast(elementi,1,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)
   call mpi_bcast(nodi,1,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)
   call mpi_bcast(nodiP,1,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)
   call mpi_bcast(nodi_P,1,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)
 endif

 allocate(P_tot(nodi_P),Ptot_old(nodi_P),LoadP_g(nodiP),P_node(nodi_P),P_sol(nodiP))
 allocate(Vel_old(nodi*ndof),Vel(nodi*ndof),res(nodi*ndof),Load_g(nodi*ndof))
 allocate(Vx(nodi),Vy(nodi),div(elementi),P_elem(elementi),Vel_res(elementi,nodi_elem*ndof))
 if(iproc.gt.0)allocate(connessioni(elementi,nodi_elem))

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     6 -  CREATION MUMPS VECTORS
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 call mumps_vectors(iproc,idV,nodi,elementi,nodi_elem,ndof,connessioni)
 idV%ICNTL(3)=10
 idV%ICNTL(14)=relaxation
 if(solver_T)then
   call mumps_vectors(iproc,idT,nodi,elementi,nodi_elem,ndofT,connessioni)
   idT%ICNTL(3)=11
   idV%ICNTL(14)=relaxation
 endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     7 - ADIMENSIONALIZATION AND BOUNDARY CONDITIONS
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 h0=altezza
 Kcref=Diff*Rhoref*Cpref
 Href=Diff*Cpref*(Tb-Ts)/(h0**2)
 t0=(h0**2)/Diff
 Diss=alpharef*Gy*h0/Cpref
 if(iproc.eq.0)then
   if(OUT_TIME)then
     time_step=time_step*365.d0*24.d0*3600.d0
     max_time_step=max_time_step*365.d0*24.d0*3600.d0
     min_time_step=min_time_step*365.d0*24.d0*3600.d0
   endif
   Ra=(Rhoref*alpharef*Gy*(altezza**3)*(Tb-Ts))/(Viscref*Diff)
   Rc=(Gy*(altezza**3))/(Viscref*Diff)
   call Dimensionless(nodi,elementi,h0,Diff,x,y,delta_x,delta_y,x_min,x_max,y_min,y_max,var_grid,thick_air,thick_BC_sx,thick_BC_dx,&
        transition_BC_sx,transition_BC_dx,xmax_elem,xmin_elem,ymax_elem,ymin_elem,larghezza,altezza,v0,thick_x,thick_y,layer_x,&
        layer_y,time_step,max_time_step,min_time_step,y_hr)
   call BC(nodi,ndof,ndofT,y_max,x,y,v0,BC_fix,BC_val,thick_BC_sx,thick_BC_dx,transition_BC_sx,transition_BC_dx,thick_air,v_sx_y,&
        v_dx_y,v_t_y,v_b_y,v_sx_x,v_dx_x,v_t_x,v_b_x,Temp,BC_fixT,BC_valT,left_v,right_v,top_v,bottom_v,left_T,right_T,top_T,&
        bottom_T,nodi_x,nodi_y,v_dep,v_in_sx,v_in_dx,t_initial,t_final,tempo)
   if(lagrangian_grid)then
     x_lg=x_lg/h0; y_lg=y_lg/h0
     dim_x_lg=dim_x_lg/h0; dim_y_lg=dim_y_lg/h0
   endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     8 - READING MARKER FILE AND INITIAL COMPOSITION
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   if(NEW_FILE_MARKERS)then
     marcatori=SUM(mark_elem_var)
   else
     ierr=nf90_open(file_marc,NF90_NOWRITE,ncid);call check(ierr)
     ierr=nf90_inq_dimid(ncid,"Markers",dimid);call check(ierr)
     ierr=nf90_inquire_dimension(ncid,dimid,len=marcatori);call check(ierr)
   endif
   allocate(n_marc(marcatori),x_marc(marcatori),y_marc(marcatori),type_marc(marcatori),eps_p(marcatori),eps_v(marcatori),&
   W_b(marcatori),W_m(marcatori),melt_fraction(marcatori),W_f(marcatori),depth(marcatori),Visc_vp(marcatori),e2t_ist(marcatori),&
   Pmarc(marcatori),Pmarc_lito(marcatori),Tmarc(marcatori),VV(marcatori),Wmax_b(marcatori),theta_mark(marcatori),&
   theta_visc(marcatori),theta_plast(marcatori),L_marc(marcatori,ndof,ndof),F_v(marcatori,ndof,ndof),F_p(marcatori,ndof,ndof),&
   theta_r_v(marcatori),theta_r_p(marcatori),eps1_v(marcatori),eps2_v(marcatori),eps1_p(marcatori),eps2_p(marcatori),&
   spin(marcatori))

   if(NEW_FILE_MARKERS)then
     print *,''
     print *,'Creating markers vectors and file...'
     call Create_markers(file_world,elementi,marcatori,MARKERS_DISTRIBUTION,init_num_mat,xmin_elem*h0,ymin_elem*h0,delta_x*h0,&
          delta_y*h0,y_min*h0,y_max*h0,thick_air*h0,n_marc,x_marc,y_marc,type_marc,melt_fraction,W_b,W_m,W_f,mark_elem_var,&
          F_v,F_p,ndof,eps_v,eps_p)
     call Write_markers(file_marc,x_marc,y_marc,n_marc,type_marc,marcatori,W_b,W_f,melt_fraction,W_m,ndof,F_v,F_p,eps_v,eps_p)
   else
     print *,''
     print *,'Reading markers from file...'
     call Read_markers(file_marc,x_marc,y_marc,n_marc,type_marc,marcatori,W_b,W_f,melt_fraction,W_m,ndof,F_v,F_p,eps_v,eps_p)
   endif
   print *,'- Total number of markers: ',marcatori
   deallocate(mark_elem_var)

   open(unit=666,file='./output_18/new.data',status='replace')
   if(.not.equilib)then
     VV=1; Tmarc=Temp_top; L_marc=0.d0
     call Strain(0.d0,VV,marcatori,healing,healing_rate,thermal_act,Tmarc,L_marc,F_v,F_p,theta_r_v,theta_r_p,eps1_v,eps2_v,eps1_p,&
          eps2_p,theta_visc,theta_plast,eps_v,eps_p,ndof,e2t_ist,spin,theta_mark)
   endif

   x_marc=x_marc/h0; y_marc=y_marc/h0
   marcatoritot=maxval(n_marc); C=0
   allocate(elem_marc(marcatoritot),colonna_marc(marcatoritot))
   y_temp=y_min
   do i=1,marcatori
if(((((x_marc(i)-0.5d0)*dcos(135.d0*(acos(-1.0d0)/180.0d0)))+((y_marc(i)-0.5d0)*dsin(135.d0*(acos(-1.0d0)/180.0d0))))/0.1d0)**2+&
(((-(x_marc(i)-0.5d0)*dsin(135.d0*(acos(-1.0d0)/180.0d0)))+((y_marc(i)-0.5d0)*dcos(135.d0*(acos(-1.0d0)/180.0d0))))/0.05d0)**2&
.le.1.d0.and.x_marc(i).gt.0.5d0.and.y_marc(i).gt.0.5d0)type_marc(i)=2

if(((((x_marc(i)-0.5d0)*dcos(135.d0*(acos(-1.0d0)/180.0d0)))+((y_marc(i)-0.5d0)*dsin(135.d0*(acos(-1.0d0)/180.0d0))))/0.1d0)**2+&
(((-(x_marc(i)-0.5d0)*dsin(135.d0*(acos(-1.0d0)/180.0d0)))+((y_marc(i)-0.5d0)*dcos(135.d0*(acos(-1.0d0)/180.0d0))))/0.05d0)**2&
.le.1.d0.and.x_marc(i).le.0.5d0.and.y_marc(i).le.0.5d0)type_marc(i)=3

if(((((x_marc(i)-0.5d0)*dcos(135.d0*(acos(-1.0d0)/180.0d0)))+((y_marc(i)-0.5d0)*dsin(135.d0*(acos(-1.0d0)/180.0d0))))/0.1d0)**2+&
(((-(x_marc(i)-0.5d0)*dsin(135.d0*(acos(-1.0d0)/180.0d0)))+((y_marc(i)-0.5d0)*dcos(135.d0*(acos(-1.0d0)/180.0d0))))/0.05d0)**2&
.le.1.d0.and.x_marc(i).gt.0.5d0.and.y_marc(i).le.0.5d0)type_marc(i)=4

if(((((x_marc(i)-0.5d0)*dcos(135.d0*(acos(-1.0d0)/180.0d0)))+((y_marc(i)-0.5d0)*dsin(135.d0*(acos(-1.0d0)/180.0d0))))/0.1d0)**2+&
(((-(x_marc(i)-0.5d0)*dsin(135.d0*(acos(-1.0d0)/180.0d0)))+((y_marc(i)-0.5d0)*dcos(135.d0*(acos(-1.0d0)/180.0d0))))/0.05d0)**2&
.le.1.d0.and.x_marc(i).le.0.5d0.and.y_marc(i).gt.0.5d0)type_marc(i)=5

if(((((x_marc(i)-0.5d0)*dcos(135.d0*(acos(-1.0d0)/180.0d0)))+((y_marc(i)-0.5d0)*dsin(135.d0*(acos(-1.0d0)/180.0d0))))/0.05d0)**2+&
(((-(x_marc(i)-0.5d0)*dsin(135.d0*(acos(-1.0d0)/180.0d0)))+((y_marc(i)-0.5d0)*dcos(135.d0*(acos(-1.0d0)/180.0d0))))/0.025d0)**2&
.le.1.d0.and.x_marc(i).gt.0.5d0.and.y_marc(i).gt.0.5d0)type_marc(i)=6

if(((((x_marc(i)-0.5d0)*dcos(135.d0*(acos(-1.0d0)/180.0d0)))+((y_marc(i)-0.5d0)*dsin(135.d0*(acos(-1.0d0)/180.0d0))))/0.05d0)**2+&
(((-(x_marc(i)-0.5d0)*dsin(135.d0*(acos(-1.0d0)/180.0d0)))+((y_marc(i)-0.5d0)*dcos(135.d0*(acos(-1.0d0)/180.0d0))))/0.025d0)**2&
.le.1.d0.and.x_marc(i).le.0.5d0.and.y_marc(i).le.0.5d0)type_marc(i)=7

if(((((x_marc(i)-0.5d0)*dcos(135.d0*(acos(-1.0d0)/180.0d0)))+((y_marc(i)-0.5d0)*dsin(135.d0*(acos(-1.0d0)/180.0d0))))/0.05d0)**2+&
(((-(x_marc(i)-0.5d0)*dsin(135.d0*(acos(-1.0d0)/180.0d0)))+((y_marc(i)-0.5d0)*dcos(135.d0*(acos(-1.0d0)/180.0d0))))/0.025d0)**2&
.le.1.d0.and.x_marc(i).gt.0.5d0.and.y_marc(i).le.0.5d0)type_marc(i)=8

if(((((x_marc(i)-0.5d0)*dcos(135.d0*(acos(-1.0d0)/180.0d0)))+((y_marc(i)-0.5d0)*dsin(135.d0*(acos(-1.0d0)/180.0d0))))/0.05d0)**2+&
(((-(x_marc(i)-0.5d0)*dsin(135.d0*(acos(-1.0d0)/180.0d0)))+((y_marc(i)-0.5d0)*dcos(135.d0*(acos(-1.0d0)/180.0d0))))/0.025d0)**2&
.le.1.d0.and.x_marc(i).le.0.5d0.and.y_marc(i).gt.0.5d0)type_marc(i)=9

if(((((x_marc(i)-0.5d0)*dcos(135.d0*(acos(-1.0d0)/180.0d0)))+((y_marc(i)-0.5d0)*dsin(135.d0*(acos(-1.0d0)/180.0d0))))/0.0125d0)**2+&
(((-(x_marc(i)-0.5d0)*dsin(135.d0*(acos(-1.0d0)/180.0d0)))+((y_marc(i)-0.5d0)*dcos(135.d0*(acos(-1.0d0)/180.0d0))))/0.00625d0)**2&
.le.1.d0)type_marc(i)=10

     call Composizione(elementi,nodi,nodi_elem,connessioni,x,y,elem_x,elem_y,x_marc(i),y_marc(i),elem_marc(n_marc(i)),x_min,x_max,&
          y_min,y_max,larghezza,altezza,free_surface,colonna_marc(n_marc(i)),riga,layer_x,layer_y,n_elem_x,n_elem_y,thick_x,&
          thick_y,depth(i))
     C(elem_marc(n_marc(i)))=C(elem_marc(n_marc(i)))+1
     W_e(elem_marc(n_marc(i)))=W_e(elem_marc(n_marc(i)))+W_f(i)
     if(weak_seed)then
       do j=1,weak_number
         if(x_marc(i)*h0.ge.WEAK_POS_X(j)-WEAK_DIM_X(j)/2.d0.and.x_marc(i)*h0.le.WEAK_POS_X(j)+WEAK_DIM_X(j)/2.d0.and.&
            y_marc(i)*h0.ge.WEAK_POS_Y(j)-WEAK_DIM_Y(j)/2.d0.and.y_marc(i)*h0.le.WEAK_POS_Y(j)+WEAK_DIM_Y(j)/2.d0)then
           if(weak_plastic)then
             e0w=e0; e1w=e1
           else
             e0w=e0v; e1w=e1v
           endif
           if(weak_type.eq.1)then
             weak=e1w
           elseif(weak_type.eq.2)then
             call random_number(e2rdm)
             weak=(e2rdm+e0w)*dexp(-(x_marc(i)*h0-WEAK_POS_X(j))**2/(2.d0*(WEAK_DIM_X(j)/8.d0)**2))
           elseif(weak_type.eq.3)then
             weak=(((1.d0-DCOS(2.d0*pi*((x_marc(i)*h0-WEAK_POS_X(j))/6.d03)))+(1.d0-DCOS(2.d0*pi*((y_marc(i)*h0-WEAK_POS_Y(j))/&
                     6.d03))))/4.d0)+e0w
           endif
           if(weak_plastic)then
             eps_p(i)=weak
           else
             eps_v(i)=weak
           endif
         endif
       enddo
     endif
     if(.not.free_surface.and.y_temp(colonna_marc(n_marc(i))).lt.y_marc(i).and.(type_marc(i).eq.t_cont.or.type_marc(i).eq.t_oc))&
        y_temp(colonna_marc(n_marc(i)))=y_marc(i)
   enddo
   print 1005,marcatori
   close(1)

   RhoC=0.d0
   do i=1,marcatori
     if(type_marc(i).eq.t_mantleM)then
       RhoC(elem_marc(n_marc(i)))=RhoC(elem_marc(n_marc(i)))+(Rho_M(t_mantle)/dble(C(elem_marc(n_marc(i)))))
     else
       RhoC(elem_marc(n_marc(i)))=RhoC(elem_marc(n_marc(i)))+(Rho_M(type_marc(i))/dble(C(elem_marc(n_marc(i)))))
     endif
   enddo

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     9 - UPPER BOUNDARY
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   if(.not.air_layer)then
     allocate(x_chain(1),y_chain(1))
     x_chain(1)=x_min
     y_chain(1)=y_max
   else
     chain=((dx-1)*elem_x)+1
     allocate(x_chain(chain),y_chain(chain))
     delta_chain=larghezza/chain
     do i=1,chain
       x_chain(i)=x_min+(larghezza/(chain-1))*(i-1)
       call Composizione(elementi,nodi,nodi_elem,connessioni,x,y,elem_x,elem_y,x_chain(i),y_min,&
            em,x_min,x_max,y_min,y_max,larghezza,altezza,free_surface,&
            colonna,riga,layer_x,layer_y,n_elem_x,n_elem_y,thick_x,thick_y,depth(i))
       call Composizione(elementi,nodi,nodi_elem,connessioni,x,y,elem_x,elem_y,x_chain(i),y_temp(colonna),&
            em,x_min,x_max,y_min,y_max,larghezza,altezza,free_surface,&
            colonna,riga,layer_x,layer_y,n_elem_x,n_elem_y,thick_x,thick_y,depth(i))
       y_chain(i)=ymax_elem(em)-eps
       if(i.gt.1.and.y_chain(i).ne.y_chain(i-1))y_chain(i)=(y_temp(colonna)-y_chain(i-1))*&
         ((x_chain(i)-x_chain(i-1))/(xmax_elem(em)-x_chain(i-1)))+y_chain(i-1)
     enddo
     if(thick_air.eq.0.d0)y_chain=y_max
   endif
   deallocate(y_temp)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     10 - CALCULATION INITIAL PROPERTIES
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   call cpu_time(t1)
   print *,'- Initial properties:'

   call Initial_PT(elementi,nodi_elem,nodi,x,y,connessioni,Temp,Telem,x_elem,y_elem,elem_x,elem_y,delta_x,delta_y,RhoC,p_initial,&
        Press_0,Rhoref,Tref/(Tb-Ts),Ra,Rc,p_initial_n,.false.)
   call PTe2_marc(elem_marc,n_marc,marcatori,marcatoritot,connessioni,elementi,nodi,delta_x,xmin_elem,x_marc,y_marc,y,nodi_elem,&
        Temp,p_initial_n*Viscref/t0,L_nodi,exx_nodi,eyy_nodi,exy_nodi,Tb,Ts,ndof,e2t_ist,Tmarc,Pmarc,p_initial_n*Viscref/t0,&
        Pmarc_lito,num_mat,type_marc,L_marc,theta_mark,spin)  
   Rho=0.d0; Cp=0.d0; alpha=0.d0; Hr=0.d0; Kc=0.d0; RhoC=0.d0; eps1_p_elem=0.d0; eps1_v_elem=0.d0; melt_elem=0.d0; w_b_elem=0.d0
   theta_p_elem=0.d0; theta_v_elem=0.d0; eps2_p_elem=0.d0; eps2_v_elem=0.d0; theta_rp_elem=0.d0; theta_rv_elem=0.d0
   do i=1,marcatori
     call Marker_properties(Rho_marc,Cp_marc,alpha_marc,Tmarc(i),Pmarc(i),materiale(type_marc(i)),Rho_marcC,Rho_M(type_marc(i)),&
          Cp_M(type_marc(i)),alpha_M(type_marc(i)),Tref_M(type_marc(i)),Rho_M(t_mantle),W_b(i),delta_water)
     call Elemental_properties(C(elem_marc(n_marc(i))),Cp_marc,Rho_marc,alpha_marc,Rho_melt,Cp_melt,alpha_melt,Rho_marcC,&
          Hr_M(type_marc(i)),Kc_M(type_marc(i)),Rhoref,Cpref,Kcref,RhoC(elem_marc(n_marc(i))),Rho(elem_marc(n_marc(i))),&
          Cp(elem_marc(n_marc(i))),alpha(elem_marc(n_marc(i))),Hr(elem_marc(n_marc(i))),Kc(elem_marc(n_marc(i))),melt_fraction(i),&
          alpharef,Href,eps1_p(i),eps1_v(i),eps1_p_elem(elem_marc(n_marc(i))),eps1_v_elem(elem_marc(n_marc(i))),&
          melt_elem(elem_marc(n_marc(i))),W_b(i),w_b_elem(elem_marc(n_marc(i))),radio_exp,y_hr,depth(i),&
          theta_visc(i),theta_plast(i),theta_p_elem(elem_marc(n_marc(i))),theta_v_elem(elem_marc(n_marc(i))),eps2_p(i),eps2_v(i),&
          eps2_p_elem(elem_marc(n_marc(i))),eps2_v_elem(elem_marc(n_marc(i))),theta_r_v(i),theta_r_p(i),theta_rv_elem(elem_marc&
          (n_marc(i))),theta_rp_elem(elem_marc(n_marc(i))))
   enddo
   DRho=RhoC-Rhoref
   call Linear_visc(media,marcatori,elementi,n_marc,marcatoritot,elem_marc,type_marc,C,melt_fraction,Viscref,Visc,Visc_vp,&
        type_elem,num_mat)
   if(equilib)Visc=1.D21/Viscref

   if(phase_changes)then
     allocate(Dens(elementi))
     Dens=0.d0; tol_rho=1.d0; it=1
     do while(tol_rho.gt.1.d-05.and.it.le.10)
       call Initial_PT(elementi,nodi_elem,nodi,x,y,connessioni,Temp,Telem,x_elem,y_elem,elem_x,elem_y,delta_x,delta_y,RhoC,&
            p_initial,Press_0,Rhoref,Tref/(Tb-Ts),Ra,Rc,p_initial_n,phase_changes)
       call PTe2_marc(elem_marc,n_marc,marcatori,marcatoritot,connessioni,elementi,nodi,delta_x,xmin_elem,x_marc,y_marc,y,&
            nodi_elem,Temp,p_initial_n*Viscref/t0,L_nodi,exx_nodi,eyy_nodi,exy_nodi,Tb,Ts,ndof,e2t_ist,Tmarc,Pmarc,p_initial_n*&
            Viscref/t0,Pmarc_lito,num_mat,type_marc,L_marc,theta_mark,spin)      
       Rho=0.d0; Cp=0.d0; alpha=0.d0; Hr=0.d0; Kc=0.d0; RhoC=0.d0; eps1_p_elem=0.d0; eps1_v_elem=0.d0; melt_elem=0.d0; w_b_elem=0.d0
       theta_p_elem=0.d0; theta_v_elem=0.d0; eps2_p_elem=0.d0; eps2_v_elem=0.d0; theta_rp_elem=0.d0; theta_rv_elem=0.d0
       do i=1,marcatori
         call marker_ph_changes_properties(Rho_marc,Cp_marc,alpha_marc,Tmarc(i),Pmarc(i),materiale(type_marc(i)),maxTph_m,maxPph_m,&
              minTph_m,minPph_m,rho_ph_M,cp_ph_M,alpha_ph_M,maxTph_UC,maxPph_UC,minTph_UC,minPph_UC,rho_ph_UC,cp_ph_UC,alpha_ph_UC,&
              maxTph_LC,maxPph_LC,minTph_LC,minPph_LC,rho_ph_LC,cp_ph_LC,alpha_ph_LC,maxTph_O,maxPph_O,minTph_O,minPph_O,rho_ph_O,&
              cp_ph_O,alpha_ph_O,maxTph_S,maxPph_S,minTph_S,minPph_S,rho_ph_S,cp_ph_S,alpha_ph_S,maxTph_Sp,maxPph_Sp,minTph_Sp,&
              minPph_Sp,rho_ph_SP,cp_ph_Sp,alpha_ph_Sp,Rho_marcC,ph_points_M_T,ph_points_M_P,ph_points_UC_T,ph_points_UC_P,&
              ph_points_LC_T,ph_points_LC_P,ph_points_O_T,ph_points_O_P,ph_points_S_T,ph_points_S_P,ph_points_Sp_T,ph_points_Sp_P,&
              Cpref,alpharef)
         call Elemental_properties(C(elem_marc(n_marc(i))),Cp_marc,Rho_marc,alpha_marc,Rho_melt,Cp_melt,alpha_melt,Rho_marcC,&
              Hr_M(type_marc(i)),Kc_M(type_marc(i)),Rhoref,Cpref,Kcref,RhoC(elem_marc(n_marc(i))),Rho(elem_marc(n_marc(i))),&
              Cp(elem_marc(n_marc(i))),alpha(elem_marc(n_marc(i))),Hr(elem_marc(n_marc(i))),Kc(elem_marc(n_marc(i))),&
              melt_fraction(i),alpharef,Href,eps1_p(i),eps1_v(i),eps1_p_elem(elem_marc(n_marc(i))),&
              eps1_v_elem(elem_marc(n_marc(i))),melt_elem(elem_marc(n_marc(i))),W_b(i),w_b_elem(elem_marc(n_marc(i))),radio_exp,&
              y_hr,depth(i),theta_visc(i),theta_plast(i),theta_p_elem(elem_marc(n_marc(i))),theta_v_elem(elem_marc(n_marc(i))),&
              eps2_p(i),eps2_v(i),eps2_p_elem(elem_marc(n_marc(i))),eps2_v_elem(elem_marc(n_marc(i))),theta_r_v(i),theta_r_p(i),&
              theta_rv_elem(elem_marc(n_marc(i))),theta_rp_elem(elem_marc(n_marc(i))))
       enddo
       norm_rho=dsqrt(sum(RhoC**2)); norm_drho=dsqrt(sum((RhoC-Dens)**2)); tol_rho=norm_drho/norm_rho
       it=it+1; Dens=RhOC
     enddo
     deallocate(Dens)
     DRho=RhoC-Rhoref
     call Initial_PT(elementi,nodi_elem,nodi,x,y,connessioni,Temp,Telem,x_elem,y_elem,elem_x,elem_y,delta_x,delta_y,RhoC,p_initial,&
          Press_0,Rhoref,Tref/(Tb-Ts),Ra,Rc,p_initial_n,phase_changes)
   endif

   call cpu_time(t2)
   print 1013,t2-t1
   print *,''

   it=0; dt0=0.d0; nt=0
 endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     11 - BEGIN OF TIME STEP
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 dt=0.d0
 if(OUT_TIME)then
   t_initial=t_initial/1.d06; t_final=t_final/1.d06; out_file_tm=out_file_tm/1.d06
 endif
 tempo=t_initial
 if(power_law.and..not.equilib)then
   ic_max=it_max; ic_min=2
 else
   ic_max=1; ic_min=1
 endif
 if(penalty)then
   ip_min=2; if(ip_max.eq.1)ip_min=1
 else
   ip_max=1; ip_min=1
 endif

 do while(tempo.le.t_final)
 if(iproc.eq.0)then
   it=it+1
   print *,''
   print *,'****************************************************************************************'
   print *,''
   print 1006,it
   print 1007,dt
   print 1008,tempo
   print 1012,marcatori
   print *,''

   if(v_dep)call BC(nodi,ndof,ndofT,y_max,x,y,v0,BC_fix,BC_val,thick_BC_sx,thick_BC_dx,transition_BC_sx,transition_BC_dx,thick_air,&
                 v_sx_y,v_dx_y,v_t_y,v_b_y,v_sx_x,v_dx_x,v_t_x,v_b_x,Temp,BC_fixT,BC_valT,left_v,right_v,top_v,bottom_v,left_T,&
                 right_T,top_T,bottom_T,nodi_x,nodi_y,v_dep,v_in_sx,v_in_dx,t_initial,t_final,tempo)
 endif
 if(nproc.gt.1)call mpi_bcast(it,1,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     12 - SOLVER OF MOMENTUM EQUATION
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 if(it.eq.1)then
   Vel_old=1.d0; ptot_old=1.d0; norm_dvel=1.d0; norm_vel=1.d0; norm_dP=1.d0; norm_P=1.d0; norm_res=1.d0; norm_r0=1.d0; Vel_res=0.d0
 endif
 if(iproc.eq.0)then
   VV=1; p_elem_old=0.d0; ic=1; nl_out=1
   open(unit=10,file='mumps_info_v',status='unknown')
   rewind(10)

! 12.1 - VELOCITY CALCULATION

   call cpu_time(t1)
   print *,'- Momentum solution:'
   print *,'  Facticulating...'
   allocate(K_loc(nodi_elem*ndof,nodi_elem*ndof),Load(nodi_elem*ndof),Load_noBC(nodi_elem*ndof),res_loc(nodi_elem*ndof),&
            G_loc(nodi_elem*ndof,nodi_elemP),LoadP(nodi_elemP),GT(NZ),K_d(nodi*ndof))
 endif
 if(nproc.gt.1)call mpi_bcast(ic,1,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)

! BEGIN OF NON-LINEAR CYCLE
 do while((max(norm_res/norm_r0,norm_dvel/norm_vel,norm_dP/norm_P).gt.tol.and.ic.le.ic_max).or.(ic.le.ic_min))
   if(iproc.eq.0)then
     ip=1; div=1.d0; P_elem=0.d0; P_node=0.d0
   endif
   if(nproc.gt.1)call mpi_bcast(div,elementi,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)
   if(nproc.gt.1)call mpi_bcast(ip,1,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)
! BEGIN OF UZAWA CICLE
   do while((maxval(dabs(div*t0)).gt.tolV.and.ip.le.ip_max).or.(ip.le.ip_min))
     if(iproc.eq.0)then
       ip=ip+1; res=0.d0; counter=0
       idV%RHS=0.d0; idV%A_ELT=0.d0; Load_g=0.d0
       if(.not.penalty)then
         GT=0.d0; LoadP_g=0.d0; K_d=0.d0
       endif
       do j=1,elem_y
         do i=1,elem_x
           indice=elem_x*(j-1)+i
           K_loc=0.d0; Load=0.d0; G_loc=0.d0; LoadP=0.d0
           do ig=1,ngauss
             Tgauss=0.d0
             call Matrici(ngauss,ndof,nodi_elem,elementi,nodi,connessioni,x,y,indice,ig,B,D_mu,D_l,dvolu,N,Np,dC,nodi_elemP,Npm,&
                  element_type,xg,yg)
             if(.not.penalty)G_loc=G_loc-matmul(transpose(B),Npm)*dvolu
             do k=1,nodi_elem
               Tgauss=Tgauss+Temp(connessioni(indice,k))*N(k)
             enddo
             DTemp=Tgauss-(Tref/(Tb-Ts))
             if(phase_changes)DTemp=0.d0
             K_loc=K_loc+dvolu*Visc(indice)*matmul(matmul(transpose(B),D_mu),B)
             do k=1,nodi_elem
               Load((k*ndof)-1)=Load((k*ndof)-1)+dvolu*(dC(k,1)*(P_elem(indice)*t0/Viscref))
               if(open.or.phase_changes)then
                 Load(k*ndof)=Load(k*ndof)+dvolu*(Rc*RhoC(indice)*N(k)-Ra*DTemp*N(k)+(dC(k,2)*(P_elem(indice)*t0/Viscref)))
               else
                 Load(k*ndof)=Load(k*ndof)+dvolu*(Rc*DRho(indice)*N(k)-Ra*DTemp*N(k)+(dC(k,2)*(P_elem(indice)*t0/Viscref)))
               endif
             enddo
           enddo
           Load_noBC=Load*Viscref/(t0*h0)
           call Matrici(ngaussP,ndof,nodi_elem,elementi,nodi,connessioni,x,y,indice,1,B,D_mu,D_l,dvolu,N,Np,dC,nodi_elemP,Npm,&
                element_type,xg,yg)
           if(penalty)then
             K_loc=K_loc+dvolu*PF*Visc(indice)*matmul(matmul(transpose(B),D_l),B)
           endif
           if(open)call BC_open(i,j,p_initial(indice),p_initial_n(connessioni(indice,1)),p_initial_n(connessioni(indice,2)),&
                        delta_x(indice),delta_y(indice),nodi_elem,ndof,left_v,right_v,bottom_v,Load)
           if(free_surface)call Stabilization(j,indice,dt0,RhoC,K_loc,elementi,elem_y,x,y,connessioni,nodi_elem,nodi,ndof,Rc,&
                                theta_stab)
           call BC_fixed(ndof,nodi_elem,nodi,connessioni,elementi,indice,BC_fix,BC_val,K_loc,Load,G_loc,LoadP,nodi_elemP,penalty)
           res_loc=matmul(K_loc*Viscref/(h0**2),Vel_res(indice,:)*v0)-Load*Viscref/(t0*h0)
           call assembla(ndof,nodi_elem,nodi,connessioni,elementi,indice,K_loc,Load,Load_noBC,res_loc,counter,Load_g,res,idV%RHS,&
           idV%A_ELT,nodi_elemP,LoadP_g,LoadP,G_loc,GT,NZ,penalty,COLIND,RWPTR,nodiP,connessioniP,K_d)
         enddo
       enddo
     endif
     if(nproc.gt.1)call mpi_bcast(ip,1,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)
     idV%ICNTL(5)=1
     idV%ICNTL(7)=0
     if(penalty)then
       call solver_penalty(iproc,nodi,ndof,Vx,Vy,Vel,idV)
     else
       call solver_uzawa_pcg(iproc,nodi,nodiP,ndof,Vx,Vy,Vel,P_sol,LoadP_g,tolM,iterM,idV,pre_cond)
     endif
     if(iproc.eq.0)then
       call Elemental_strain(elem_x,elem_y,delta_y,connessioni,elementi,nodi_elem,ngaussP,ndof,nodi,x,y,Vx,Vy,flux_sx,flux_dx,exx,&
            eyy,exy,Vy_elem,div,P_elem,h0,t0,Viscref,PF,Kc,Temp,q_x,q_y,penalty,element_type,spin_elem)
       if(element_type.eq.1.and..not.penalty)then
         P_elem=P_sol*Viscref/t0
       elseif(element_type.eq.2.or.element_type.eq.3)then
         P_node=P_sol*Viscref/t0
       endif
     endif
     if(nproc.gt.1)call mpi_bcast(div,elementi,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)
   enddo
! END OF UZAWA CYCLE

! 12.2 - CALCULATION PRESSURE AND VISCOSITY

   if(iproc.eq.0)then
     if(courant_number)then
       dt0=Cn*min(dabs(minval(delta_x)/maxval(dabs(Vx))),dabs(minval(delta_y)/maxval(dabs(Vy))))
     else
         dt0=time_step
     endif
     if(dt0.gt.max_time_step)dt0=max_time_step
     if(dt0.lt.min_time_step)dt0=min_time_step
     if(OUT_TIME)then
       dt=dt0*t0/(1.d06*365.d0*24.d0*3600.d0)
     else
       dt=dt0*t0
     endif
     if(tempo+dt.gt.t_final.and.tempo.ne.t_final)dt=t_final-tempo
     dpress_elem=dabs(P_elem-P_elem_old)
     P_elem_old=P_elem
     if(element_type.eq.1)then
       shape=N
     elseif(element_type.eq.2.or.element_type.eq.3)then
       shape=Np
     endif
     call Smooth_Pressure(elementi,elem_x,elem_y,nodi_elem,nodi_elemP,nodi,n_press,nodi_P,connessioni,chain,x_chain*h0,y_chain*h0,&
          x*h0,y*h0,delta_x*h0,delta_y*h0,P_elem,shape,exx,eyy,exy,Plito,Rho*Rhoref,Gy,thick_air*h0,Press_0,element_type,P_node)
     call Nodal_Pressure(nodi_elem,delta_x*h0,delta_y*h0,connessioni,elementi,nodi,P_elem,P_node,Plito,Plito_nodi,n_press,&
          element_type,nodi_P,norm_press_volume,open,phase_changes,P_tot,Press_0,altezza*h0,larghezza*h0,norm_press,elem_x,elem_y,&
          thick_air,Vx,Vy)
     call Nodal_Strain(elementi,nodi,nodi_elem,connessioni,ndof,xmin_elem,delta_x,t0,x,y,Vx,Vy,exx_nodi,eyy_nodi,exy_nodi,L_nodi,&
          element_type)
     call PTe2_marc(elem_marc,n_marc,marcatori,marcatoritot,connessioni,elementi,nodi,delta_x,xmin_elem,x_marc,y_marc,y,nodi_elem,&
          Temp,P_tot,L_nodi,exx_nodi,eyy_nodi,exy_nodi,Tb,Ts,ndof,e2t_ist,Tmarc,Pmarc,Plito_nodi,Pmarc_lito,num_mat,type_marc,&
          L_marc,theta_mark,spin)
     if(power_law.and..not.equilib)then
       call Viscosita(coeffA,ndisl,Va,Ea,Cohe_0,coeffAdf,Eadf,Vadf,teta_fr_0,num_mat,materiale,Rgas,elem_marc,pi,Visc_M,&
                       grain_m,grain_p,Visc_max,Visc_min,C,elementi,media,Viscref,Visc,marcatori,marcatoritot,Pmarc,Tmarc,Visc_vp,&
                       n_marc,type_marc,eps_p,eps_v,e2t_ist,VV,W_b,melt_fraction,teta_fr_inf,Cohe_inf,Ws,e0,e1,e0v,e1v,alpham_dl,&
                       alpham_df,rw,OH_0,Pmarc_lito,diffusion,rheology,eff_average,f_scale,uniaxial,teta_elem,cohe_elem,&
                       idratazione,peierls,Ea_pe,ndisl_pe,Va_pe,coeffA_pe,type_elem,def_elem)
     elseif(.not.power_law.and..not.equilib)then
       call Linear_visc(media,marcatori,elementi,n_marc,marcatoritot,elem_marc,type_marc,C,melt_fraction,Viscref,Visc,Visc_vp,&
            type_elem,num_mat)
     endif
     do i=1,elementi
       do k=1,nodi_elem
         Vel_res(i,(k*ndof)-1)=Vx(connessioni(i,k))
         Vel_res(i,k*ndof)=Vy(connessioni(i,k))
       enddo
     enddo
   endif
   if(nproc.gt.1)then
     call mpi_bcast(Vel,nodi*ndof,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)
     call mpi_bcast(P_tot,nodi_P,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)
     call mpi_bcast(res,nodi*ndof,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)
     call mpi_bcast(Load_g,nodi*ndof,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)
   endif
   norm_vel=dsqrt(sum(Vel**2)); norm_dvel=dsqrt(sum((Vel-Vel_old)**2))
   norm_P=dsqrt(sum(P_tot**2)); norm_dP=dsqrt(sum((P_tot-ptot_old)**2))
   norm_res=dsqrt(sum(res**2)); if(ic.eq.1)norm_r0=dsqrt(sum(Load_g**2))
   if(OUT_FILE_nl_vtu.and.iproc.eq.0)call Output_nl_vtu(OUT_VEL,OUT_DIR,it,ic,elementi,nodi_elem,nodi_P,connessioni,x*h0,y*h0,&
                                          Visc*Viscref,P_tot,dabs(P_tot-Ptot_old)/norm_P,P_elem_old,dPress_elem,Vel*v0,&
                                          dabs(Vel-Vel_old)/norm_vel,res/norm_r0,ndof,e2_elem/t0,OUT_MODEL,OUT_PHASE)
   if(OUT_FILE_nl.and.iproc.eq.0)call Output_nl(OUT_VEL,OUT_DIR,it,ic,it_max,norm_res/norm_r0,norm_dvel/norm_vel,norm_dP/norm_P,&
                                      minval(P_tot-Plito_nodi),maxval(P_tot-Plito_nodi),minval(P_elem_old-Plito),&
                                      maxval(P_elem_old-Plito),minval(Visc*Viscref),maxval(Visc*Viscref),minval(Vx*v0),&
                                      maxval(Vx*v0),minval(Vy*v0),maxval(Vy*v0),OUT_MODEL,OUT_PHASE)
   Vel_old=Vel; ptot_old=P_tot
   if(.not.penalty)norm_res=0.d0
   if(iproc.eq.0.and.ic.eq.10*nl_out.and.ic.lt.100.and.max(norm_res/norm_r0,norm_dvel/norm_vel).gt.tol)then
     print 1016,ic,max(norm_res/norm_r0,norm_dvel/norm_vel,norm_dP/norm_P)
     nl_out=nl_out+1
   elseif(iproc.eq.0.and.ic.eq.10*nl_out.and.ic.ge.100.and.max(norm_res/norm_r0,norm_dvel/norm_vel).gt.tol)then
     print 1017,ic,max(norm_res/norm_r0,norm_dvel/norm_vel,norm_dP/norm_P)
     nl_out=nl_out+1
   endif
   if(iproc.eq.0)ic=ic+1
   if(nproc.gt.1)call mpi_bcast(ic,1,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)
 enddo
! END OF NON-LINEAR CYCLE

 if(iproc.eq.0)then
   theta_rad=0.5D0*DATAN2(2.D0*exy,exx-eyy)
   dirx=DCOS(theta_rad); diry=DSIN(theta_rad)
   theta_deg=theta_rad*180.D0/ACOS(-1.D0)
   e_1=0.5D0*(exx+eyy)+DSQRT(0.25D0*(exx-eyy)**2+exy**2)
   e_2=0.5D0*(exx+eyy)-DSQRT(0.25D0*(exx-eyy)**2+exy**2)
   e2_elem=dsqrt(0.5D0*(exx**2+eyy**2)+exy**2)
   where(DABS(e_1)+DABS(e_2).gt.0.D0)
     Einc=DABS(e_1+e_2)/(DABS(e_1)+DABS(e_2))
   endwhere
   s2=dsqrt((0.5D0*((2*Visc*exx)**2+(2*Visc*eyy)**2)+(2*Visc*exy)**2))*Viscref/t0
   if(shear)Hs=exx*(2.d0*Visc*exx)+eyy*(2.d0*Visc*eyy)+exy*(4.d0*Visc*exy)
   if(adiabatic)Hd=alpha*Rho*Vy_elem*Telem

   print *,'  Done!'
   call cpu_time(t2)
   if(power_law.and..not.equilib)then
     print 1011,ic-1
     print 1010,max(norm_res/norm_r0,norm_dvel/norm_vel,norm_dP/norm_P),tol
   endif
   print 1013,t2-t1
   print 1015,(t2-t1)*nproc
   print *,''
   deallocate(K_loc,Load,Load_noBC,res_loc,G_loc,LoadP,GT,K_d)
   close(10)   
 endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     13 - WRITING FILES
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 if(iproc.eq.0)then
   if(lagrangian_grid)call Advection_lgrid(free_surface,nodi_lg,elementi,nodi,nodi_elem,connessioni,elem_x,elem_y,layer_x,layer_y,&
                           n_elem_x,n_elem_y,x,y,x_min,x_max,y_min,y_max,larghezza,altezza,thick_x,thick_y,Vx,Vy,dt0,delta_x,&
                           xmin_elem,x_lg,y_lg,em_lg,elem_lg,conn_lg,eps,elem_x_lg+1,elem_y_lg+1,dim_y_lg)
   if(it.eq.1.or.(OUT_TYPE.and.(tempo+dt/2.d0.ge.(dble(nt)*OUT_FILE_tm)+t_initial.or.(tempo-dt/2.d0.le.(dble(nt)*OUT_FILE_tm)+&
                  t_initial.and.tempo.ge.(dble(nt)*OUT_FILE_tm)+t_initial))).or.(.not.OUT_TYPE.and.(it-1).eq.nt).or.&
                  (tempo.eq.t_final))then
     call cpu_time(t1)
     if(markers_out)then
       call cpu_time(t1)
       print *,'- Writing Markers file...'          
       call Output_markers(OUT_DIR,x_marc*h0,y_marc*h0,n_marc,type_marc,VV,marcatori,Pmarc,Tmarc,W_b,W_f,melt_fraction,W_m,e2t_ist,&
            Visc_vp*Viscref,nt,tempo,OUT_MODEL,OUT_PHASE,melting,power_law,solver_T,idratazione,theta_mark,theta_visc,theta_plast,&
            theta_r_v,theta_r_p,eps1_v,eps2_v,eps1_p,eps2_p,spin)
       call cpu_time(t2)
       print 1014,t2-t1
       print *,''
     endif
     print *,'- Writing Solution files...'
     call Output_solution(OUT_VEL,OUT_DIR,elementi,n_press,nodi_P,connessioni,x*h0,y*h0,x_elem*h0,y_elem*h0,Temp*(Tb-Ts),Vx,Vy,v0,&
          Cp*Cpref,Visc*Viscref,Rho*Rhoref,Kc*Kcref,Telem*(Tb-Ts),P_tot,P_tot-Plito_nodi,s2,Hr*Href*Rho*Rhoref,Hs*Viscref/(t0**2),&
          Hd*alpharef*(Tb-Ts)*Rhoref*Gy*v0,tempo,alpha*alpharef,melting,phase_changes,C,OUT_TYPE,nt,OUT_FILE_nb,it,-q_x*Kcref*&
          (Tb-Ts)/h0,-q_y*Kcref*(Tb-Ts)/h0,power_law,teta_elem,cohe_elem,eps1_p_elem,eps1_v_elem,type_elem,def_elem,shear,&
          adiabatic,solver_T,melt_elem,OUT_MODEL,OUT_PHASE,w_b_elem,W_e/C,element_type,dt,t_final,idratazione,nodi_x,nodi_y,elem_x,&
          elem_y,dirx,diry,e2_elem/t0,theta_deg,Einc,theta_v_elem,theta_p_elem,eps2_p_elem,eps2_v_elem,theta_rv_elem,theta_rp_elem,&
          spin_elem)
     if(lagrangian_grid)call Output_lgrid(it,tempo,x_lg*h0,y_lg*h0,OUT_TYPE,nodi_lg,elem_lg,conn_lg,dim_x_lg*h0,dim_y_lg*h0,em_lg,&
                             nt,OUT_FILE_nb)
     call cpu_time(t2)
     print 1014,t2-t1
     print *,''
   endif

   if(OUT_FILE_nl_it)then
     if(it.eq.1)then
       open(unit=1,file=TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'//TRIM(OUT_PHASE)//'/Iterations_flux.txt',status='replace')
     else
       open(unit=1,file=TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'//TRIM(OUT_PHASE)//'/Iterations_flux.txt',status='old',&
            position='append')
     endif
     write(1,*)it,tempo,ic-1,SUM(flux_sx),SUM(flux_dx)
     close(1)
   endif
   if(OUT_TYPE)then
     tempo=tempo+dt
   else
     tempo=it+1
   endif
 endif

 if(nproc.gt.1)call mpi_bcast(tempo,1,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     14 - SOLVER OF ENERGY EQUATION
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 if(solver_T)then
   if(iproc.eq.0)open(unit=11,file='mumps_info_T',status='unknown')
   if(iproc.eq.0.and.tempo.le.t_final)then
     call cpu_time(t1)
     print *,'- Energy solution:'
     print *,'  Facticulating...'
     if(power_law.and..not.equilib)print *,'  Do not worry, it is much faster than momentum solution!'
     allocate(K_loc(nodi_elem*ndofT,nodi_elem*ndofT),K_Mc(nodi_elem*ndofT,nodi_elem*ndofT),K_K(nodi_elem*ndofT,nodi_elem*ndofT),&
              G_loc(nodi_elem*ndof,nodi_elemP))
     allocate(Load(nodi_elem*ndofT),N1(nodi_elem,1),NTT(nodi_elem,1),Vel1(1,ndof),LoadP(nodi_elemP))

     idT%RHS=0.d0; idT%A_ELT=0.d0; counter=0
     do i=1,elementi
       K_loc=0.d0; Load=0.d0
       do ig=1,ngauss
         Vel1=0.d0
         call Matrici(ngauss,ndof,nodi_elem,elementi,nodi,connessioni,x,y,i,ig,B,D_mu,D_l,dvolu,N,Np,dC,nodi_elemP,Npm,&
              element_type,xg,yg)
         N1(:,1)=N(:)
         do j=1,nodi_elem
           Load(j)=Load(j)+((Rho(i)*Hr(i))+(Hs(i)*Diss/Ra)+(Hd(i)*Diss))*N(j)*dvolu*dt0
           Vel1(1,1)=Vel1(1,1)+Vx(connessioni(i,j))*N(j)
           Vel1(1,2)=Vel1(1,2)+Vy(connessioni(i,j))*N(j)
         enddo
         Veltot=dsqrt((Vel1(1,1)**2)+(Vel1(1,2)**2))
         tau1=min(delta_x(i),delta_y(i))/(2.d0*Veltot)
         tau2=teta*dt0
         tau3=((min(delta_x(i),delta_y(i))**2)*(RhoC(i)/Rhoref)*Cp(i))/Kc(i)
         tau=((1.d0/(tau1**rtau))+(1.d0/(tau2**rtau))+(1.d0/(tau3**rtau)))**(-1.d0/rtau)
         NTT=N1+(tau*matmul(dC,transpose(Vel1)))
         K_K=(matmul(dC,transpose(dC))*Kc(i)+matmul(NTT,matmul(Vel1,transpose(dC)))*(RhoC(i)/Rhoref)*Cp(i))*dvolu
         K_Mc=matmul(N1,transpose(N1))*Cp(i)*(RhoC(i)/Rhoref)*dvolu
         K_loc=K_loc+K_Mc+(K_K*dt0*teta)
         Load=Load+matmul(K_Mc-K_K*(1.d0-teta)*dt0,Temp(connessioni(i,:)))
       enddo
       call BC_fixed(ndofT,nodi_elem,nodi,connessioni,elementi,i,BC_fixT,BC_valT,K_loc,Load,G_loc,LoadP,nodi_elemP,penalty)
       do ine1=1,nodi_elem
         ilg=connessioni(i,ine1) 
         do ine2=1,nodi_elem
           counter=counter+1   
           idT%A_ELT(counter)=K_loc(ine2,ine1) 
         enddo
         idT%RHS(ilg)=idT%RHS(ilg)+Load(ine1)    
       enddo
     enddo
     deallocate(K_loc,K_Mc,K_K,G_loc)
     deallocate(Load,N1,NTT,Vel1,LoadP)
   endif
   call mpi_barrier(MPI_COMM_WORLD,ierr)
   idT%ICNTL(5)=1
   idT%ICNTL(7)=0
   idT%JOB=6
   call DMUMPS(idT)

   if(iproc.eq.0.and.tempo.le.t_final)then
     Temp=idT%RHS
     print *,'  Done!'
     call cpu_time(t2)
     print 1013,t2-t1
     print 1015,(t2-t1)*nproc
     print *,''
     Telem=0.d0; N=0.25D0
     do i=1,elementi
       do j=1,nodi_elem
         Telem(i)=Telem(i)+Temp(connessioni(i,j))*N(j)
       enddo
     enddo
   endif
   if(iproc.eq.0)close(11)
 endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     15 - CALCULATION of HYDRATION AND MELTING
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 if(iproc.eq.0)then
   W_f=0.D0; Wmax_b=0.D0    
   melt_oc=.false.; p_oc=maxval(Plito)
   do i=1,marcatori
     call melt(materiale(type_marc(i)),W_b(i),W_f(i),W_e(elem_marc(n_marc(i))),melt_fraction(i),Pmarc(i),Tmarc(i),Rho_melt,&
          Rho_M,alpha_M,Cp_M,Tref_M,num_mat,Cp_melt,alpha_melt,W_m(i),Wmax_b(i),kappa_melt,gamma,melting,chi,lambda,DH2O,&
          A1,A2,A3,x_t,y_t,tol_melt,Hl,t_oc,t_mantleM,t_lmantle,type_marc(i),melt_oc(colonna_marc(n_marc(i))),ocean,melt_ext,&
          p_oc(colonna_marc(n_marc(i))))

     if(serpentine.and.(materiale(type_marc(i)).eq.'lithospheric mantle'.or.materiale(type_marc(i)).eq.'asthenospheric mantle'.or.&
        materiale(type_marc(i)).eq.'wet mantle').and.VV(i).eq.5.and.eps_p(i).gt.e0)call serpentinization(Pmarc(i),Tmarc(i),&
        type_marc(i),elem_marc(n_marc(i)),elem_x,def_elem,elementi,t_serp)

     if(materiale(type_marc(i)).eq.'serpentine')call deserpentinization(Pmarc(i),Tmarc(i),type_marc(i),t_mantle)

     if(melt_oc(colonna_marc(n_marc(i))).and.Pmarc(i).le.p_oc(colonna_marc(n_marc(i))).and.(materiale(type_marc(i)).eq.&
        'lithospheric mantle'.or.materiale(type_marc(i)).eq.'serpentine'.or.materiale(type_marc(i)).eq.'asthenospheric mantle'.or.&
        materiale(type_marc(i)).eq.'wet mantle'))call oceanization(Pmarc(i),Tmarc(i),type_marc(i),t_oc)

     !if(idratazione)call water_markers(phase_changes,it,marcatori,num_mat,type_marc,marcatoritot,elem_marc,ph_points_T,&
     !                                 ph_points_P,n_marc,elementi,elem_x,W_b,Wmax_b,WX,WXs,W_e,materiale,t_mantle,&
     !                                 t_serp,t_wet,C,W_f,Tmarc,Pmarc,H2O_0,H2O_wet,e1,eps_p,VV,Pmarc_lito,H2O_serp,H2O_ocean,ic)

   enddo
endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     16 - MARKERS AND SURFACE ADVECTION
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 if(iproc.eq.0.and.tempo.le.t_final)then
   if(erosione.and..not.equilib)then
     call cpu_time(t1)
     print *,'- Erosion and sedimentation:'
   endif
   call Upper_Boundary(x,y,nodi,nodi_x,nodi_y,Vx,Vy,dt0,delta_x,delta_y,connessioni,nodi_elem,elementi,chain,x_chain,y_chain,&
        elem_x,elem_y,larghezza,altezza,h0,v0,eps,free_surface,erosione,thick_air,xmin_elem,ymin_elem,esp_m,esp_n,kappa_f,kappa_d,&
        x_min,x_max,y_min,y_max,g_coeff,gsed_coeff,p_coeff,sealevel,poro_s,poro_sh,zporo_s,zporo_sh,ratio,L_coeff,kappa_s,kappa_sh,&
        kappa_fsed,kappa_dsed,layer_x,layer_y,n_elem_x,n_elem_y,thick_x,thick_y,sed_layer,element_type,air_layer,x_elem,y_elem)
   if(erosione.and..not.equilib)then
     call cpu_time(t2)
     print 1013,t2-t1
     print *,''
   endif
   call cpu_time(t1)
   print *,'- Markers advection and new composition:'
   allocate(n_marc_a(SUM(nmin)),type_marc_a(SUM(nmin)),elem_marc_a(SUM(nmin)),x_marc_a(SUM(nmin)),y_marc_a(SUM(nmin)),&
            W_b_a(SUM(nmin)),W_m_a(SUM(nmin)),melt_fraction_a(SUM(nmin)),W_f_a(SUM(nmin)),n_marc_tmp(marcatori),&
            type_marc_tmp(marcatori),elem_marc_tmp(marcatoritot),x_marc_tmp(marcatori),y_marc_tmp(marcatori),&
            W_b_tmp(marcatori),W_f_tmp(marcatori),W_m_tmp(marcatori),F_v_tmp(marcatori,ndof,ndof),F_p_tmp(marcatori,ndof,ndof),&
            epsv_tmp(marcatori),epsp_tmp(marcatori),melt_fraction_tmp(marcatori),inside(marcatori),marc_in_elem(elementi,maxval&
            (nmax*2)),colonna_marc_a(SUM(nmin)),colonna_marc_tmp(marcatoritot),depth_tmp(marcatori),depth_a(SUM(nmin)),F_v_a&
            (SUM(nmin),ndof,ndof),F_p_a(SUM(nmin),ndof,ndof),epsv_a(SUM(nmin)),epsp_a(SUM(nmin)),VV_a(SUM(nmin)),VV_tmp(marcatori),&
            L_marc_a(SUM(nmin),ndof,ndof),L_marc_tmp(marcatori,ndof,ndof))
   call Advezione(elementi,elem_x,elem_y,nodi,nodi_elem,x,y,x_marc,y_marc,n_marc,marcatori,marcatoritot,elem_marc,Vx,Vy,&
        connessioni,dt0,C,nmax,larghezza,altezza,x_min,x_max,y_min,y_max,ndof,vel_corr,runge,layer_x,layer_y,n_elem_x,n_elem_y,&
        thick_x,thick_y,inside,marc_in,marc_in_elem,marc_agg,type_marc,W_b,W_f,W_m,melt_fraction,free_surface,erosione,chain,&
        x_chain,y_chain,t_air,t_sed,n_marc_tmp,type_marc_tmp,elem_marc_tmp,x_marc_tmp,y_marc_tmp,W_b_tmp,W_f_tmp,W_m_tmp,&
        melt_fraction_tmp,colonna_marc,colonna_marc_tmp,depth,depth_tmp,F_v,F_p,eps_v,eps_p,F_v_tmp,F_p_tmp,epsv_tmp,epsp_tmp,&
        ndof,L_marc,L_marc_tmp,VV,VV_tmp)
   if(check_markers)call Add_remove_markers(free_surface,elementi,nmin,nmax,nodi,nodi_elem,connessioni,marc_in_elem,marcatori,&
                         marcatoritot,n_marc,type_marc,delta_x,xmin_elem,ymin_elem,ymax_elem,x,y,x_marc,y_marc,larghezza,W_b,W_f,&
                         W_m,melt_fraction,C,n_marc_a,type_marc_a,elem_marc_a,x_marc_a,y_marc_a,W_b_a,W_f_a,W_m_a,melt_fraction_a,&
                         marc_in,marc_agg,erosione,elem_x,elem_y,t_sed,equilib,sed_layer,colonna_marc,colonna_marc_a,depth_a,&
                         F_v,F_p,eps_v,eps_p,F_v_a,F_p_a,epsv_a,epsp_a,ndof,L_marc,L_marc_a,VV,VV_a)
   deallocate(n_marc,type_marc,elem_marc,x_marc,y_marc,W_b,W_f,W_m,melt_fraction,colonna_marc,depth,e2t_ist,Visc_vp,&
              Pmarc,Pmarc_lito,Tmarc,VV,Wmax_b,theta_visc,theta_plast,theta_mark,L_marc,F_v,F_p,theta_r_v,theta_r_p,eps1_v,eps2_v,&
              eps1_p,eps2_p,eps_v,eps_p,spin)
   allocate(n_marc(marc_in+marc_agg),type_marc(marc_in+marc_agg),elem_marc(marcatoritot+marc_agg),x_marc(marc_in+marc_agg),&
            y_marc(marc_in+marc_agg),W_b(marc_in+marc_agg),W_f(marc_in+marc_agg),&
            W_m(marc_in+marc_agg),melt_fraction(marc_in+marc_agg),colonna_marc(marcatoritot+marc_agg),depth(marc_in+marc_agg),&
            e2t_ist(marc_in+marc_agg),Pmarc(marc_in+marc_agg),Pmarc_lito(marc_in+marc_agg),Tmarc(marc_in+marc_agg),&
            Visc_vp(marc_in+marc_agg),VV(marc_in+marc_agg),Wmax_b(marc_in+marc_agg),theta_visc(marc_in+marc_agg),&
            theta_plast(marc_in+marc_agg),theta_mark(marc_in+marc_agg),L_marc(marc_in+marc_agg,ndof,ndof),F_v(marc_in+marc_agg,&
            ndof,ndof),F_p(marc_in+marc_agg,ndof,ndof),theta_r_v(marc_in+marc_agg),theta_r_p(marc_in+marc_agg),&
            eps1_v(marc_in+marc_agg),eps2_v(marc_in+marc_agg),eps1_p(marc_in+marc_agg),eps2_p(marc_in+marc_agg),&
            eps_v(marc_in+marc_agg),eps_p(marc_in+marc_agg),spin(marc_in+marc_agg))
   call Refine_markers(x_marc,y_marc,n_marc,marcatori,marcatoritot,elem_marc,type_marc,W_b,W_m,W_f,melt_fraction,inside,marc_in,&
        marc_agg,n_marc_a,type_marc_a,elem_marc_a,x_marc_a,y_marc_a,W_b_a,W_f_a,W_m_a,melt_fraction_a,n_marc_tmp,type_marc_tmp,&
        elem_marc_tmp,x_marc_tmp,y_marc_tmp,W_b_tmp,W_f_tmp,W_m_tmp,melt_fraction_tmp,colonna_marc,colonna_marc_a,colonna_marc_tmp,&
        depth,depth_tmp,depth_a,F_v,F_p,eps_v,eps_p,F_v_tmp,F_p_tmp,epsv_tmp,epsp_tmp,F_v_a,F_p_a,epsv_a,epsp_a,ndof,L_marc,&
        L_marc_tmp,L_marc_a,VV,VV_tmp,VV_a)
   deallocate(n_marc_a,type_marc_a,elem_marc_a,x_marc_a,y_marc_a,W_b_a,W_m_a,melt_fraction_a,W_f_a,n_marc_tmp,type_marc_tmp,&
              elem_marc_tmp,x_marc_tmp,y_marc_tmp,W_b_tmp,W_m_tmp,melt_fraction_tmp,W_f_tmp,inside,marc_in_elem,colonna_marc_a,&
              colonna_marc_tmp,depth_tmp,depth_a,F_v_a,F_p_a,epsv_a,epsp_a,F_v_tmp,F_p_tmp,epsv_tmp,epsp_tmp,L_marc_a,L_marc_tmp,&
              VV_a,VV_tmp)
   call cpu_time(t2)
   print 1013,t2-t1
   print *,''
   print *,'****************************************************************************************'
 endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     16 - PHASE CHANGES AND NEW ELEMENTAL PROPERTIES
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 if(iproc.eq.0)then
   call PTe2_marc(elem_marc,n_marc,marcatori,marcatoritot,connessioni,elementi,nodi,delta_x,xmin_elem,x_marc,y_marc,y,nodi_elem,&
        Temp,P_tot,L_nodi,exx_nodi,eyy_nodi,exy_nodi,Tb,Ts,ndof,e2t_ist,Tmarc,Pmarc,Plito_nodi,Pmarc_lito,num_mat,type_marc,&
        L_marc,theta_mark,spin)
   if(.not.equilib)call Strain(dt0*t0,VV,marcatori,healing,healing_rate,thermal_act,Tmarc/(Tb-Ts),L_marc,F_v,F_p,theta_r_v,&
                        theta_r_p,eps1_v,eps2_v,eps1_p,eps2_p,theta_visc,theta_plast,eps_v,eps_p,ndof,e2t_ist,spin,theta_mark)
  
   Rho=0.d0; Cp=0.d0; alpha=0.d0; Hr=0.d0; Kc=0.d0; RhoC=0.d0; eps1_p_elem=0.d0; eps1_v_elem=0.d0; melt_elem=0.d0; w_b_elem=0.d0
   theta_p_elem=0.d0; theta_v_elem=0.d0; eps2_p_elem=0.d0; eps2_v_elem=0.d0; theta_rp_elem=0.d0; theta_rv_elem=0.d0
   do i=1,marcatori
     if(phase_changes)then
       call marker_ph_changes_properties(Rho_marc,Cp_marc,alpha_marc,Telem(elem_marc(n_marc(i)))*(Tb-Ts),&
            P_elem(elem_marc(n_marc(i))),materiale(type_marc(i)),maxTph_m,maxPph_m,minTph_m,minPph_m,rho_ph_M,cp_ph_M,alpha_ph_M,&
            maxTph_UC,maxPph_UC,minTph_UC,minPph_UC,rho_ph_UC,cp_ph_UC,alpha_ph_UC,maxTph_LC,maxPph_LC,minTph_LC,minPph_LC,&
            rho_ph_LC,cp_ph_LC,alpha_ph_LC,maxTph_O,maxPph_O,minTph_O,minPph_O,rho_ph_O,cp_ph_O,alpha_ph_O,maxTph_S,maxPph_S,&
            minTph_S,minPph_S,rho_ph_S,cp_ph_S,alpha_ph_S,maxTph_Sp,maxPph_Sp,minTph_Sp,minPph_Sp,rho_ph_SP,cp_ph_Sp,alpha_ph_Sp,&
            Rho_marcC,ph_points_M_T,ph_points_M_P,ph_points_UC_T,ph_points_UC_P,ph_points_LC_T,ph_points_LC_P,ph_points_O_T,&
            ph_points_O_P,ph_points_S_T,ph_points_S_P,ph_points_Sp_T,ph_points_Sp_P,Cpref,alpharef)
     else
       call Marker_properties(Rho_marc,Cp_marc,alpha_marc,Tmarc(i),Pmarc(i),materiale(type_marc(i)),Rho_marcC,Rho_M(type_marc(i)),&
            Cp_M(type_marc(i)),alpha_M(type_marc(i)),Tref_M(type_marc(i)),Rho_M(t_mantle),W_b(i),delta_water)
     endif
     call Elemental_properties(C(elem_marc(n_marc(i))),Cp_marc,Rho_marc,alpha_marc,Rho_melt,Cp_melt,alpha_melt,Rho_marcC,&
          Hr_M(type_marc(i)),Kc_M(type_marc(i)),Rhoref,Cpref,Kcref,RhoC(elem_marc(n_marc(i))),Rho(elem_marc(n_marc(i))),&
          Cp(elem_marc(n_marc(i))),alpha(elem_marc(n_marc(i))),Hr(elem_marc(n_marc(i))),Kc(elem_marc(n_marc(i))),melt_fraction(i),&
          alpharef,Href,eps1_p(i),eps1_v(i),eps1_p_elem(elem_marc(n_marc(i))),eps1_v_elem(elem_marc(n_marc(i))),&
          melt_elem(elem_marc(n_marc(i))),W_b(i),w_b_elem(elem_marc(n_marc(i))),radio_exp,y_hr,depth(i),theta_visc(i),&
          theta_plast(i),theta_p_elem(elem_marc(n_marc(i))),theta_v_elem(elem_marc(n_marc(i))),eps2_p(i),eps2_v(i),&
          eps2_p_elem(elem_marc(n_marc(i))),eps2_v_elem(elem_marc(n_marc(i))),theta_r_v(i),theta_r_p(i),theta_rv_elem(elem_marc&
          (n_marc(i))),theta_rp_elem(elem_marc(n_marc(i))))
   enddo
   DRho=RhoC-Rhoref
 endif

 call mpi_barrier(MPI_COMM_WORLD,ierr)
 enddo
! END TIME STEP

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     17 - FINALIZATION
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 if(iproc.eq.0)then
   print *,''
   print *,'****************************************************************************************'
   print *,''
   print *,'Simulation ended, well done!'
   print *,'Just one more minute to create final files...'
   if(final_distribution)then
     write(filename,'(A,"/Final_grid.nc")') trim(out_dir)//'/'//trim(out_model)//'/'//trim(out_phase)
     call Write_grid(filename,layer_x,layer_y,nodi,elementi,nodi_elem,n_elem_x,n_elem_y,connessioni,thick_x*h0,thick_y*h0,&
          Temp*(Tb-Ts),x*h0,y*h0)

     write(filename,'(A,"/Final_markers.nc")') trim(out_dir)//'/'//trim(out_model)//'/'//trim(out_phase)
     call Write_markers(filename,x_marc*h0,y_marc*h0,n_marc,type_marc,marcatori,W_b,W_f,melt_fraction,W_m,ndof,F_v,F_p,eps_v,eps_p)
   endif
   print *,'Done!'
   print *,''
   print *,'****************************************************************************************'
   print *,'----------------------------------- HAVE A NICE DAY!! ----------------------------------'
   print *,'****************************************************************************************'
   print *,''

   deallocate(x,y,Temp,exx_nodi,eyy_nodi,exy_nodi,L_nodi)
   deallocate(BC_val,BC_fix,BC_valT,BC_fixT)
   deallocate(N,Np,dC,B,Npm,shape)
   if(.not.penalty)deallocate(COLIND,RWPTR)
   deallocate(x_elem,y_elem,xmax_elem,ymax_elem,xmin_elem,ymin_elem,delta_x,delta_y,C,nmin,nmax,Visc,Hr,Kc,W_e,Rho,RhoC,Cp,alpha,&
              Hs,Hd,Vy_elem,q_x,q_y,eps1_p_elem,eps1_v_elem,melt_elem,sed_layer,w_b_elem,melt_oc,p_initial,p_oc,type_elem,def_elem,&
              s2,Plito,teta_elem,cohe_elem,flux_sx,flux_dx,DRho,exx,eyy,exy,dpress_elem,p_elem_old,theta_rad,theta_deg,dirx,diry,&
              e_1,e_2,Einc,e2_elem,theta_v_elem,theta_p_elem,eps2_p_elem,eps2_v_elem,theta_rv_elem,theta_rp_elem,spin_elem)
   deallocate(connessioni,connessioniP)
   deallocate(W_b,W_m,W_f,n_marc,x_marc,y_marc,type_marc,melt_fraction,elem_marc,colonna_marc,L_marc,F_v,F_p,theta_r_v,theta_r_p,&
              eps1_v,eps2_v,eps1_p,eps2_p,eps_v,eps_p,theta_mark,depth,e2t_ist,Pmarc,Pmarc_lito,Tmarc,VV,Visc_vp,Wmax_b,theta_visc,&
              theta_plast,spin)
   if(solver_T)deallocate(idT%ELTPTR,idT%ELTVAR,Telem)
   if(lagrangian_grid)deallocate(x_lg,y_lg,conn_lg,em_lg)
   deallocate(x_chain,y_chain)
   if(phase_changes)then
     deallocate(rho_ph_M,cp_ph_M,alpha_ph_M,rho_ph_UC,cp_ph_UC,alpha_ph_UC,rho_ph_LC,cp_ph_LC,alpha_ph_LC,&
                rho_ph_O,cp_ph_O,alpha_ph_O,rho_ph_S,cp_ph_S,alpha_ph_S,rho_ph_SP,cp_ph_Sp,alpha_ph_Sp)
   endif
   deallocate(materiale,Rho_M,Cp_M,alpha_M,Visc_M,Hr_M,Kc_M,ndisl,Ea,Va,coeffA,Eadf,Vadf,coeffAdf,teta_fr_0,Cohe_0,Tref_M,&
              teta_fr_inf,Cohe_inf,Ws,Visc_min,Visc_max,rheology,f_scale,diffusion,peierls,Ea_pe,ndisl_pe,Va_pe,coeffA_pe,&
              uniaxial,grain_m,grain_p)
   deallocate(Plito_nodi)
 endif
 deallocate(thick_x,thick_y,n_elem_x,n_elem_y,weak_dim_x,weak_dim_y,weak_pos_x,weak_pos_y)
 deallocate(Ptot_old,Vel_old,Vel,Vel_res,Vx,Vy,P_tot,P_elem,P_node,P_sol,res,div,Load_g,LoadP_g)
 deallocate(idV%A_ELT,idV%RHS)
 if(solver_T)deallocate(idT%A_ELT,idT%RHS)
 call mpi_finalize(ierr)

1001 format(' - Total nodes:',i8)
1002 format(' - Total elements:',i8)
1003 format(' - Width of the domain (km):',f8.3)
1004 format(' - Height of the domain (km):',f8.3)
1005 format(' - Initial markers:',i8)
1006 format(' Iteration:',i6)
1007 format(' - Time step (Ma):',f11.6)
1008 format(' - Total time (Ma):',f11.6)
1010 format('   - Non-linear convergence:',g10.3,1x,'(Tolerance:',g10.3,1x,')')
1011 format('   - Non-linear iterations performed:',i4)
1012 format(' - Markers:',i8)
1013 format('   - Calculation time (s): ',g10.3)
1014 format('   - Writing time (s): ',g10.3)
1015 format('   - Total CPU time (s): ',g10.3)
1016 format('   'i2,' non-linear iterations performed and convergence still at',g10.3,1x,', this could be long...')
1017 format('   'i3,' non-linear iterations performed and convergence still at',g10.3,1x,', this could be long...')

contains

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     17 - SUBROUTINES
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine parametri_random(e0,e1,rho,kc,hr,ea_dl,va_dl,n_dl,A_dl,ea_df,va_df,A_df,cs,fr,nm,materiale,directory,weak,file,UCC,LCC,&
 Mantle,Sed,Serp,UOC,loc,OUT_DIR,OUT_MODEL,OUT_PHASE)

 Implicit none

 character(len=100) :: line,text
 character(len=500) :: command
 integer :: pos,i
 character(len=*),intent(in) :: directory,weak,file,OUT_DIR,OUT_MODEL,OUT_PHASE,UCC,LCC,Mantle,Sed,Serp,UOC,loc,materiale(nm)
 integer,intent(in) :: nm
 double precision, intent(inout) :: e0,e1,rho(nm),kc(nm),hr(nm),ea_dl(nm),va_dl(nm),n_dl(nm),A_dl(nm),ea_df(nm),va_df(nm),A_df(nm),&
 cs(nm),fr(nm) 

 open(unit=1,file=TRIM(directory)//'/'//TRIM(weak)//'/'//TRIM(file),status='old',action='read')
 read(1,'(A)')line
 line=adjustl(line)
 pos=index(line,' ')
 text=adjustl(line(1:pos-1))
 read(line(pos+1:),*)e0
 read(1,'(A)')line
 line=adjustl(line)
 pos=index(line,' ')
 text=adjustl(line(1:pos-1))
 read(line(pos+1:),*)e1
 close(1)
 command='cp -f '//TRIM(directory)//'/'//TRIM(weak)//'/'//TRIM(file)//' '//TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'&
                //TRIM(OUT_PHASE)//'/parametri_random.txt'
 call system(command)

 do i=1,nm
   if(materiale(i).eq.'upper continental crust')then
     open(unit=1,file=TRIM(directory)//'/'//TRIM(UCC)//'/'//TRIM(file),status='old',action='read')
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)rho(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)kc(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)hr(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)ea_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)va_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)n_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)A_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)ea_df(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)va_df(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)A_df(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)cs(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)fr(i)
     close(1)
     command='cp -f '//TRIM(directory)//'/'//TRIM(UCC)//'/'//TRIM(file)//' '//TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'&
                    //TRIM(OUT_PHASE)//'/proprieta_UCC_random.txt'
     call system(command)
   elseif(materiale(i).eq.'lower continental crust')then
     open(unit=1,file=TRIM(directory)//'/'//TRIM(LCC)//'/'//TRIM(file),status='old',action='read')
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)rho(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)kc(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)hr(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)ea_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)va_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)n_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)A_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)ea_df(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)va_df(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)A_df(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)cs(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)fr(i)
     close(1)
     command='cp -f '//TRIM(directory)//'/'//TRIM(LCC)//'/'//TRIM(file)//' '//TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'&
                    //TRIM(OUT_PHASE)//'/proprieta_LCC_random.txt'
     call system(command)
   elseif(materiale(i).eq.'upper oceanic crust')then
     open(unit=1,file=TRIM(directory)//'/'//TRIM(UOC)//'/'//TRIM(file),status='old',action='read')
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)rho(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)kc(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)hr(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)ea_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)va_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)n_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)A_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)ea_df(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)va_df(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)A_df(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)cs(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)fr(i)
     close(1)
     command='cp -f '//TRIM(directory)//'/'//TRIM(UOC)//'/'//TRIM(file)//' '//TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'&
                    //TRIM(OUT_PHASE)//'/proprieta_UOC_random.txt'
     call system(command)
   elseif(materiale(i).eq.'lower oceanic crust')then
     open(unit=1,file=TRIM(directory)//'/'//TRIM(loc)//'/'//TRIM(file),status='old',action='read')
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)rho(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)kc(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)hr(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)ea_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)va_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)n_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)A_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)ea_df(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)va_df(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)A_df(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)cs(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)fr(i)
     close(1)
     command='cp -f '//TRIM(directory)//'/'//TRIM(loc)//'/'//TRIM(file)//' '//TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'&
                    //TRIM(OUT_PHASE)//'/proprieta_loc_random.txt'
     call system(command)
   elseif(materiale(i).eq.'sediments')then
     open(unit=1,file=TRIM(directory)//'/'//TRIM(Sed)//'/'//TRIM(file),status='old',action='read')
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)rho(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)kc(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)hr(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)ea_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)va_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)n_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)A_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)ea_df(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)va_df(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)A_df(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)cs(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)fr(i)
     close(1)
     command='cp -f '//TRIM(directory)//'/'//TRIM(Sed)//'/'//TRIM(file)//' '//TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'&
                    //TRIM(OUT_PHASE)//'/proprieta_Sediments_random.txt'
     call system(command)
   elseif(materiale(i).eq.'serpentine')then
     open(unit=1,file=TRIM(directory)//'/'//TRIM(Serp)//'/'//TRIM(file),status='old',action='read')
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)rho(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)kc(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)hr(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)ea_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)va_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)n_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)A_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)ea_df(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)va_df(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)A_df(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)cs(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)fr(i)
     close(1)
     command='cp -f '//TRIM(directory)//'/'//TRIM(Serp)//'/'//TRIM(file)//' '//TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'&
                    //TRIM(OUT_PHASE)//'/proprieta_Serpentine_random.txt'
     call system(command)
   elseif((materiale(i).eq.'lithospheric mantle').or.(materiale(i).eq.'asthenospheric mantle').or.(materiale(i).eq.&
          'wet mantle'))then
     open(unit=1,file=TRIM(directory)//'/'//TRIM(mantle)//'/'//TRIM(file),status='old',action='read')
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)rho(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)kc(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)hr(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)ea_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)va_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)n_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)A_dl(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)ea_df(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)va_df(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)A_df(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)cs(i)
     read(1,'(A)')line
     line=adjustl(line)
     pos=index(line,' ')
     text=adjustl(line(1:pos-1))
     read(line(pos+1:),*)fr(i)
     close(1)
     command='cp -f '//TRIM(directory)//'/'//TRIM(mantle)//'/'//TRIM(file)//' '//TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'&
                    //TRIM(OUT_PHASE)//'/proprieta_Mantle_random.txt'
     call system(command)
   endif
 enddo

 end subroutine parametri_random

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Create_grid(layer_x,layer_y,n_elem_x,n_elem_y,thick_x,thick_y,file_world,thick_air,gravity,element_type,x,y,nodi,&
 elementi,nodi_x,nodi_y,elem_x,elem_y,Temp,connessioni,nodi_elem)

 Implicit none

 character(len=50) :: output_dir='../../doc/manual/'//C_NULL_CHAR
 logical(1) :: has_output_dir=.false.
 character(len=:), allocatable :: file_name
 integer :: i,j,k,ii,jj,kk,indice,to_x,to_y,length,nodo(nodi_x,nodi_y)
 integer*8 :: random_number_seed=1.0
 double precision :: delta_x(layer_x),delta_y(layer_y),temperature,y_min,y_max
 double precision, parameter :: depth=1.D-04
 character(len=*), intent(in) :: file_world
 integer, intent(in) :: layer_x,layer_y,n_elem_x(layer_x),n_elem_y(layer_y),element_type,nodi,elementi,nodi_x,nodi_y,&
 elem_x,elem_y,nodi_elem
 double precision, intent(in) :: thick_x(layer_x),thick_y(layer_y),thick_air,gravity
 integer, intent(out) :: connessioni(elementi,nodi_elem)
 double precision, intent(out) :: Temp(nodi),x(nodi),y(nodi)

 length=LEN(TRIM(file_world))+20
 allocate(character(length) :: file_name)
 file_name=TRIM(ADJUSTL(file_world))//C_NULL_CHAR
 call create_world(cworld,file_name,has_output_dir,output_dir,random_number_seed)

 k=0
 do i=1,layer_y
   delta_y(i)=thick_y(i)/n_elem_y(i)
   if(i.eq.1)then
     if(element_type.eq.1.or.element_type.eq.2)then
       to_y=n_elem_y(i)+1
     elseif(element_type.eq.3)then
       to_y=n_elem_y(i)*2+1
     endif
   else
     if(element_type.eq.1.or.element_type.eq.2)then
       to_y=n_elem_y(i)
     elseif(element_type.eq.3)then
       to_y=n_elem_y(i)*2
     endif
   endif
   do j=1,to_y
     k=k+1; kk=0
     do ii=1,layer_x
       delta_x(ii)=thick_x(ii)/n_elem_x(ii)
       if(ii.eq.1)then
         if(element_type.eq.1.or.element_type.eq.2)then
           to_x=n_elem_x(ii)+1
         elseif(element_type.eq.3)then
           to_x=n_elem_x(ii)*2+1
         endif
       else
         if(element_type.eq.1.or.element_type.eq.2)then
           to_x=n_elem_x(ii)
         elseif(element_type.eq.3)then
           to_x=n_elem_x(ii)*2
         endif
       endif
       do jj=1,to_x
         kk=kk+1
         indice=nodi_x*(k-1)+kk
         if(kk.eq.1)then
           x(indice)=0.d0
         else
           if(element_type.eq.1.or.element_type.eq.2)then
             x(indice)=x(indice-1)+delta_x(ii)
           elseif(element_type.eq.3)then
             x(indice)=x(indice-1)+delta_x(ii)/2.d0
           endif
         endif
         if(k.eq.1)then
           y(indice)=0.d0
         else
           if(element_type.eq.1.or.element_type.eq.2)then
             y(indice)=y(indice-nodi_x)+delta_y(i)
           elseif(element_type.eq.3)then
             y(indice)=y(indice-nodi_x)+delta_y(i)/2.d0
           endif
         endif
         nodo(kk,k)=indice
       enddo
     enddo
   enddo
 enddo
 if(element_type.eq.2)then
   do j=1,elem_y
     do i=1,elem_x
       indice=elem_x*(j-1)+i
       x(nodi_x*nodi_y+indice)=(x(nodo(i,j))+x(nodo(i+1,j)))/2.d0
       y(nodi_x*nodi_y+indice)=(y(nodo(i,j))+y(nodo(i,j+1)))/2.d0
     enddo
   enddo
 endif

 y_max=maxval(y); y_min=minval(y)
 do indice=1,nodi
   if(y_max-thick_air-y(indice).ge.y_min)then
     call temperature_2d(cworld,x(indice),depth,y_max-thick_air-y(indice),gravity,temperature)
     Temp(indice)=temperature
   else
     Temp(indice)=273.15d0
   endif
 enddo

 do j=1,elem_y
   do i=1,elem_x
     indice=elem_x*(j-1)+i
     if(element_type.eq.1)then
       connessioni(indice,1)=nodo(i,j); connessioni(indice,2)=nodo(i+1,j);
       connessioni(indice,3)=nodo(i+1,j+1); connessioni(indice,4)=nodo(i,j+1)
     elseif(element_type.eq.2)then
       connessioni(indice,1)=nodo(i,j); connessioni(indice,2)=nodo(i+1,j);
       connessioni(indice,3)=nodo(i+1,j+1); connessioni(indice,4)=nodo(i,j+1); connessioni(indice,5)=nodi_x*nodi_y+indice
     elseif(element_type.eq.3)then
       connessioni(indice,1)=nodo(i*2-1,j*2-1); connessioni(indice,2)=nodo(i*2+1,j*2-1); connessioni(indice,3)=nodo(i*2+1,j*2+1)
       connessioni(indice,4)=nodo(i*2-1,j*2+1); connessioni(indice,5)=nodo(i*2,j*2-1); connessioni(indice,6)=nodo(i*2+1,j*2)
       connessioni(indice,7)=nodo(i*2,j*2+1); connessioni(indice,8)=nodo(i*2-1,j*2); connessioni(indice,9)=nodo(i*2,j*2)
     endif
    enddo
 enddo 

 call release_world(cworld)

 end subroutine Create_grid

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Write_grid(file_grid,layer_x,layer_y,nodi,elementi,nodi_elem,n_elem_x,n_elem_y,connessioni,thick_x,thick_y,Temp,x,y)

 use netcdf
 Implicit none

 integer :: ierr,ncid,dim_layer_x,dim_layer_y,dim_elem,dim_nodes,dim_el_n,var_thick_x,var_n_elem_x,var_thick_y,var_n_elem_y,&
 var_x,var_y,var_temp,var_conn
 character(len=*), intent(in) :: file_grid
 integer, intent(in) :: layer_x,layer_y,nodi,elementi,nodi_elem,n_elem_x(layer_x),n_elem_y(layer_y),connessioni(elementi,nodi_elem)
 double precision, intent(in) :: thick_x(layer_x),thick_y(layer_y),Temp(nodi),x(nodi),y(nodi)

 ierr=nf90_create(file_grid,OR(NF90_CLOBBER,NF90_NETCDF4),ncid);call check(ierr)

 ierr= nf90_def_dim(ncid,"Layer_X",layer_x,dim_layer_x);call check(ierr)
 ierr= nf90_def_dim(ncid,"Layer_Y",layer_y,dim_layer_y);call check(ierr)
 ierr= nf90_def_dim(ncid,"Elements",elementi,dim_elem);call check(ierr)
 ierr= nf90_def_dim(ncid,"Nodes",nodi,dim_nodes);call check(ierr)
 ierr= nf90_def_dim(ncid,"NodesPerElem",nodi_elem,dim_el_n);call check(ierr)

 ierr=nf90_def_var(ncid,"thick_x",NF90_DOUBLE,(/dim_layer_x/),var_thick_x);call check(ierr)
 ierr=nf90_put_att(ncid,var_thick_x,"units","m");call check(ierr)
 ierr=nf90_put_att(ncid,var_thick_x,"long_name","Layer thickness X");call check(ierr)
 ierr=nf90_def_var(ncid,"n_elem_x",NF90_INT,(/dim_layer_x/),var_n_elem_x);call check(ierr)
 ierr=nf90_put_att(ncid,var_n_elem_x,"units","-");call check(ierr)
 ierr=nf90_put_att(ncid,var_n_elem_x,"long_name","Number of elements X");call check(ierr)
 ierr=nf90_def_var(ncid,"thick_y",NF90_DOUBLE,(/dim_layer_y/),var_thick_y);call check(ierr)
 ierr=nf90_put_att(ncid,var_thick_y,"units","m");call check(ierr)
 ierr=nf90_put_att(ncid,var_thick_y,"long_name","Layer thickness Y");call check(ierr)
 ierr=nf90_def_var(ncid,"n_elem_y",NF90_INT,(/dim_layer_y/),var_n_elem_y);call check(ierr)
 ierr=nf90_put_att(ncid,var_n_elem_y,"units","-");call check(ierr)
 ierr=nf90_put_att(ncid,var_n_elem_y,"long_name","Number of elements Y");call check(ierr)
 ierr=nf90_def_var(ncid,"X",NF90_DOUBLE,(/dim_nodes/),var_x);call check(ierr)
 ierr=nf90_put_att(ncid,var_x,"units","m");call check(ierr)
 ierr=nf90_put_att(ncid,var_x,"long_name","Node coordinate X");call check(ierr)
 ierr=nf90_def_var(ncid,"Y",NF90_DOUBLE,(/dim_nodes/),var_y);call check(ierr)
 ierr=nf90_put_att(ncid,var_y,"units","m");call check(ierr)
 ierr=nf90_put_att(ncid,var_y,"long_name","Node coordinate Y");call check(ierr)
 ierr=nf90_def_var(ncid,"Temperature",NF90_DOUBLE,(/dim_nodes/),var_temp);call check(ierr)
 ierr=nf90_put_att(ncid,var_temp,"units","K");call check(ierr)
 ierr=nf90_put_att(ncid,var_temp,"long_name","Node temperature");call check(ierr)
 ierr=nf90_def_var(ncid,"Connectivity",NF90_INT,(/dim_elem,dim_el_n/),var_conn);call check(ierr)
 ierr=nf90_put_att(ncid,var_conn,"units","-");call check(ierr)
 ierr=nf90_put_att(ncid,var_conn,"long_name","Element connectivity");call check(ierr)

 ierr=nf90_enddef(ncid);call check(ierr)

 ierr=nf90_put_var(ncid,var_thick_x,thick_x);call check(ierr)
 ierr=nf90_put_var(ncid,var_n_elem_x,n_elem_x);call check(ierr)
 ierr=nf90_put_var(ncid,var_thick_y,thick_y);call check(ierr)
 ierr=nf90_put_var(ncid,var_n_elem_y,n_elem_y);call check(ierr)
 ierr=nf90_put_var(ncid,var_x,x);call check(ierr)
 ierr=nf90_put_var(ncid,var_y,y);call check(ierr)
 ierr=nf90_put_var(ncid,var_temp,Temp);call check(ierr)
 ierr=nf90_put_var(ncid,var_conn,connessioni);call check(ierr)

 ierr=nf90_close(ncid);call check(ierr)

 end subroutine Write_grid

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Read_grid_pre_allocation(file_grid,layer_x,layer_y,n_elem_x,n_elem_y,thick_x,thick_y)

 use netcdf
 Implicit none

 integer :: ierr,ncid,var_id
 character(len=*), intent(in) :: file_grid
 integer, intent(in) :: layer_x,layer_y
 integer, intent(out) :: n_elem_x(layer_x),n_elem_y(layer_y)
 double precision, intent(out) :: thick_x(layer_x),thick_y(layer_y)

 ierr=nf90_open(file_grid,NF90_NOWRITE,ncid);call check(ierr)

 ierr=nf90_inq_varid(ncid,"thick_x",var_id);call check(ierr)
 ierr=nf90_get_var(ncid,var_id,thick_x);call check(ierr)
 ierr=nf90_inq_varid(ncid,"thick_y",var_id);call check(ierr)
 ierr=nf90_get_var(ncid,var_id,thick_y);call check(ierr)
 ierr=nf90_inq_varid(ncid,"n_elem_x",var_id);call check(ierr)
 ierr=nf90_get_var(ncid,var_id,n_elem_x);call check(ierr)
 ierr=nf90_inq_varid(ncid,"n_elem_y",var_id);call check(ierr)
 ierr=nf90_get_var(ncid,var_id,n_elem_y);call check(ierr)

 ierr=nf90_close(ncid);call check(ierr)

 end subroutine Read_grid_pre_allocation

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Read_grid_post_allocation(file_grid,nodi,elementi,nodi_elem,connessioni,Temp,x,y)

 use netcdf
 Implicit none

 integer :: ierr,ncid,var_id
 character(len=*), intent(in) :: file_grid
 integer, intent(in) :: nodi,elementi,nodi_elem
 integer, intent(out) :: connessioni(elementi,nodi_elem)
 double precision, intent(out) :: Temp(nodi),x(nodi),y(nodi)

 ierr=nf90_open(file_grid,NF90_NOWRITE,ncid);call check(ierr)

 ierr=nf90_inq_varid(ncid,"X",var_id);call check(ierr)
 ierr=nf90_get_var(ncid,var_id,x);call check(ierr)
 ierr=nf90_inq_varid(ncid,"Y",var_id);call check(ierr)
 ierr=nf90_get_var(ncid,var_id,y);call check(ierr)
 ierr=nf90_inq_varid(ncid,"Temperature",var_id);call check(ierr)
 ierr=nf90_get_var(ncid,var_id,Temp);call check(ierr)
 ierr=nf90_inq_varid(ncid,"Connectivity",var_id);call check(ierr)
 ierr=nf90_get_var(ncid,var_id,connessioni);call check(ierr)

 ierr=nf90_close(ncid);call check(ierr)

 end subroutine Read_grid_post_allocation

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Create_lgrid(dim_x_lg,dim_y_lg,x_lg,y_lg,elem_x_lg,elem_y_lg,nodi_lg,elem_lg,conn_lg,xmin_lg,ymin_lg)

 Implicit none

 integer :: i,j,nodo(elem_x_lg+1,elem_y_lg+1)
 integer, intent(in) :: elem_x_lg,elem_y_lg,nodi_lg,elem_lg
 double precision, intent(in) :: dim_x_lg,dim_y_lg,xmin_lg,ymin_lg
 integer, intent(out) :: conn_lg(elem_lg,4)
 double precision, intent(out) :: x_lg(nodi_lg),y_lg(nodi_lg)

 do j=1,elem_y_lg+1
   do i=1,elem_x_lg+1
     indice=(elem_x_lg+1)*(j-1)+i
     if(i.eq.1)then
       x_lg(indice)=xmin_lg
     else
       x_lg(indice)=x_lg(indice-1)+dim_x_lg
     endif
     if(j.eq.1)then
       y_lg(indice)=ymin_lg
     else
       y_lg(indice)=y_lg(indice-(elem_x_lg+1))+dim_y_lg
     endif
     nodo(i,j)=indice
   enddo
 enddo
 do j=1,elem_y_lg
   do i=1,elem_x_lg
     indice=elem_x_lg*(j-1)+i
     conn_lg(indice,1)=nodo(i,j); conn_lg(indice,2)=nodo(i+1,j); conn_lg(indice,3)=nodo(i+1,j+1); conn_lg(indice,4)=nodo(i,j+1)
    enddo
 enddo

 end subroutine Create_lgrid

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Read_lgrid(x_lg,y_lg,nodi,elementi,connessioni,lgrid)

 Implicit none

 integer :: i,j
 character(len=*), intent(in) :: lgrid
 integer, intent(in) :: nodi,elementi
 integer, intent(out) :: connessioni(elementi,4)
 double precision, intent(out) :: x_lg(nodi),y_lg(nodi)

 open(unit=1,file=lgrid,status='old')
 read(1,*)
 read(1,*)
 read(1,*)
 read(1,*)
 read(1,*)
 do i=1,nodi
   read(1,*) x_lg(i),y_lg(i)
 enddo
 read(1,*)
 read(1,*)
 read(1,*)
 read(1,*)
 do i=1,elementi
   read(1,*) (connessioni(i,j),j=1,4)
 enddo
 close(1)
 connessioni=connessioni+1

 end subroutine Read_lgrid

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine mumps_vectors(iproc,idM,nodi,elementi,nodi_elem,ndof,connessioni)

 Implicit none
 
 integer :: i,j,k,LELTVAR,NA_ELT,counter
 integer, intent(in) :: nodi,elementi,nodi_elem,ndof,iproc,connessioni(elementi,nodi_elem)
 type(dmumps_struc)idM

 idM%N=nodi*ndof; idM%NELT=elementi; LELTVAR=elementi*(nodi_elem*ndof)
 if(idM%SYM.eq.1)then
   NA_ELT=elementi*(nodi_elem*ndof)*(nodi_elem*ndof+1)/2
 else
   NA_ELT=elementi*(nodi_elem*ndof)*(nodi_elem*ndof)
 endif
 allocate(idM%A_ELT(NA_ELT),idM%RHS(idM%N))
 if (iproc.eq.0) then
   allocate(idM%ELTPTR(idM%NELT+1),idM%ELTVAR(LELTVAR))
   do i=1,elementi
     idM%ELTPTR(i)=1+(i-1)*(nodi_elem*ndof)
   enddo
   idM%ELTPTR(elementi+1)=1+elementi*(nodi_elem*ndof)
   counter=0
   do i=1,elementi
     do j=1,nodi_elem
       do k=1,ndof
          counter=counter+1
          idM%ELTVAR(counter)=(connessioni(i,j)-1)*ndof+k
       enddo
     enddo
   enddo
 endif

 end subroutine mumps_vectors

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Dimensionless(nodi,elementi,h0,Diff,x,y,delta_x,delta_y,x_min,x_max,y_min,y_max,var_grid,aria,thick_BC_sx,thick_BC_dx,&
 transition_BC_sx,transition_BC_dx,xmax_elem,xmin_elem,ymax_elem,ymin_elem,larghezza,altezza,v0,thick_x,thick_y,layer_x,layer_y,&
 time_step,max_time_step,min_time_step,y_hr)

 implicit none

 integer, intent(in) :: nodi,elementi,layer_x,layer_y
 double precision, intent(in) :: h0,Diff
 double precision, intent(out) :: x_min,x_max,y_min,y_max,v0
 double precision, intent(inout) :: x(nodi),y(nodi),delta_x(elementi),delta_y(elementi),xmax_elem(elementi),xmin_elem(elementi),&
 ymax_elem(elementi),ymin_elem(elementi),var_grid,aria,larghezza,altezza,thick_x(layer_x),thick_y(layer_y),time_step,thick_BC_sx,&
 thick_BC_dx,transition_BC_sx,transition_BC_dx,max_time_step,min_time_step,y_hr

 x=x/h0; y=y/h0
 delta_x=delta_x/h0; delta_y=delta_y/h0
 x_min=x_min/h0; x_max=x_max/h0
 y_min=y_min/h0; y_max=y_max/h0
 var_grid=var_grid/h0; aria=aria/h0
 thick_x=thick_x/h0; thick_y=thick_y/h0
 thick_BC_sx=thick_BC_sx/h0; thick_BC_dx=thick_BC_dx/h0
 transition_BC_sx=transition_BC_sx/h0; transition_BC_dx=transition_BC_dx/h0
 xmax_elem=xmax_elem/h0; xmin_elem=xmin_elem/h0
 ymax_elem=ymax_elem/h0; ymin_elem=ymin_elem/h0
 larghezza=larghezza/h0; altezza=altezza/h0
 time_step=time_step*Diff/(h0**2)
 max_time_step=max_time_step*Diff/(h0**2); min_time_step=min_time_step*Diff/(h0**2)
 v0=Diff/h0; y_hr=y_hr/h0

 end subroutine Dimensionless

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine BC(nodi,ndof,ndofT,y_max,x,y,v0,BC_fix,BC_val,thick_BC_sx,thick_BC_dx,transition_BC_sx,transition_BC_dx,aria,v_sx_y,&
 v_dx_y,v_t_y,v_b_y,v_sx_x_in,v_dx_x_in,v_t_x,v_b_x,Temp,BC_fixT,BC_valT,left_v,right_v,top_v,bottom_v,left_T,right_T,top_T,&
 bottom_T,nodi_X,nodi_y,v_dep,v_in_sx,v_in_dx,t_initial,t_final,tempo)

 Implicit none

 integer :: i,j,indice
 double precision :: v_bottom,v_sx_x,v_dx_x
 logical, intent(in) :: left_T,right_T,top_T,bottom_T,v_dep
 integer, intent(in) :: nodi,ndof,ndofT,left_v,right_v,top_v,bottom_v,nodi_x,nodi_y
 double precision, intent(in) :: y_max,x(nodi),y(nodi),v0,v_sx_x_in,v_dx_x_in,v_t_x,v_b_x,Temp(nodi),thick_BC_sx,thick_BC_dx,&
 transition_BC_sx,transition_BC_dx,aria,v_sx_y,v_dx_y,v_t_y,v_b_y,v_in_sx,v_in_dx,t_initial,t_final,tempo
 double precision, intent(out) :: BC_val(nodi*ndof),BC_valT(nodi*ndofT)
 logical, intent(out) :: BC_fix(nodi*ndof),BC_fixT(nodi*ndofT)

 if(v_dep)then
   v_sx_x=v_in_sx+(v_sx_x_in-v_in_sx)*(tempo-t_initial)/(t_final-t_initial)
   v_dx_x=v_in_dx+(v_dx_x_in-v_in_dx)*(tempo-t_initial)/(t_final-t_initial)
 else
   v_sx_x=v_sx_x_in
   v_dx_x=v_dx_x_in
 endif

 BC_fix=.false.; BC_fixT=.false.
 do j=1,nodi_y
   do i=1,nodi_x
     indice=nodi_x*(j-1)+i
     if(i.eq.1)then
       v_sx_x=y(indice)-0.5d0
       v_bottom=-v_sx_x*(y_max-0.5D0*(y_max-aria-thick_BC_sx+y_max-aria-thick_BC_sx-transition_BC_sx))/&
                      (0.5D0*(y_max-aria-thick_BC_sx+y_max-aria-thick_BC_sx-transition_BC_sx))
       if(thick_BC_sx+transition_BC_sx.ge.y_max)v_bottom=0.d0
       if(left_v.eq.2)then
         BC_fix(((indice-1)*ndof)+1)=.true.
         BC_val(((indice-1)*ndof)+1)=0.d0
       endif
       if(left_v.eq.3.or.left_v.eq.4)then
         BC_fix(((indice-1)*ndof)+1)=.true.
         BC_fix(((indice-1)*ndof)+2)=.true.
         if(y(indice).ge.(y_max-thick_BC_sx-aria).and.y(indice).le.(y_max-aria))then
           BC_val(((indice-1)*ndof)+1)=v_sx_x
           BC_val(((indice-1)*ndof)+2)=v_sx_y
         elseif(y(indice).gt.(y_max-aria))then
           BC_val(((indice-1)*ndof)+1)=0.d0
           BC_val(((indice-1)*ndof)+2)=0.d0
         elseif(y(indice).ge.(y_max-thick_BC_sx-aria-transition_BC_sx).and.y(indice).lt.(y_max-thick_BC_sx-aria))then
           if(left_v.eq.4)BC_fix(((indice-1)*ndof)+2)=.false.
           BC_val(((indice-1)*ndof)+1)=(v_bottom+((v_sx_x-v_bottom)/transition_BC_sx*(y(indice)-(y_max-thick_BC_sx-aria-&
                                        transition_BC_sx))))
           BC_val(((indice-1)*ndof)+2)=v_sx_y
         else
           if(left_v.eq.4)BC_fix(((indice-1)*ndof)+2)=.false.
           BC_val(((indice-1)*ndof)+1)=v_bottom
           BC_val(((indice-1)*ndof)+2)=v_sx_y
         endif
       elseif(left_v.eq.5)then
         BC_fix(((indice-1)*ndof)+2)=.true.
         BC_val(((indice-1)*ndof)+2)=0.d0
       endif
       if(left_T)BC_fixT(indice)=.true.
       BC_valT(indice)=Temp(indice)
     endif
     if(i.eq.nodi_x)then
       v_dx_x=y(indice)-0.5d0
       v_bottom=-v_dx_x*(y_max-0.5D0*(y_max-aria-thick_BC_dx+y_max-aria-thick_BC_dx-transition_BC_dx))/&
                      (0.5D0*(y_max-aria-thick_BC_dx+y_max-aria-thick_BC_dx-transition_BC_dx))
       if(thick_BC_dx+transition_BC_dx.ge.y_max)v_bottom=0.d0
       if(right_v.eq.2)then
         BC_fix(((indice-1)*ndof)+1)=.true.
         BC_val(((indice-1)*ndof)+1)=0.d0
       endif
       if(right_v.eq.3.or.right_v.eq.4)then
         BC_fix(((indice-1)*ndof)+1)=.true.
         BC_fix(((indice-1)*ndof)+2)=.true.
         if(y(indice).ge.(y_max-thick_BC_dx-aria).and.y(indice).le.(y_max-aria))then
           BC_val(((indice-1)*ndof)+1)=v_dx_x
           BC_val(((indice-1)*ndof)+2)=v_dx_y
         elseif(y(indice).gt.(y_max-aria))then
           BC_val(((indice-1)*ndof)+1)=0.d0
           BC_val(((indice-1)*ndof)+2)=0.d0
         elseif(y(indice).ge.(y_max-thick_BC_dx-aria-transition_BC_dx).and.y(indice).lt.(y_max-thick_BC_dx-aria))then
           if(right_v.eq.4)BC_fix(((indice-1)*ndof)+2)=.false.
           BC_val(((indice-1)*ndof)+1)=(v_bottom+((v_dx_x-v_bottom)/transition_BC_dx*(y(indice)-(y_max-thick_BC_dx-aria-&
                                        transition_BC_dx))))
           BC_val(((indice-1)*ndof)+2)=v_dx_y
         else
           if(right_v.eq.4)BC_fix(((indice-1)*ndof)+2)=.false.
           BC_val(((indice-1)*ndof)+1)=v_bottom
           BC_val(((indice-1)*ndof)+2)=v_dx_y
         endif
       elseif(left_v.eq.5)then
         BC_fix(((indice-1)*ndof)+2)=.true.
         BC_val(((indice-1)*ndof)+2)=0.d0
       endif
       if(right_T)BC_fixT(indice)=.true.
       BC_valT(indice)=Temp(indice)
     endif
     if(j.eq.1)then
       if(bottom_v.eq.2)then
         BC_fix(((indice-1)*ndof)+2)=.true.
         BC_val(((indice-1)*ndof)+2)=0.d0
       elseif(bottom_v.eq.3)then
         BC_fix(((indice-1)*ndof)+1)=.true.
         BC_val(((indice-1)*ndof)+1)=v_b_x
         BC_fix(((indice-1)*ndof)+2)=.true.
         BC_val(((indice-1)*ndof)+2)=v_b_y
       elseif(bottom_v.eq.4)then
         BC_fix(((indice-1)*ndof)+2)=.true.
         BC_val(((indice-1)*ndof)+2)=v_b_y
       elseif(left_v.eq.5)then
         BC_fix(((indice-1)*ndof)+1)=.true.
         BC_val(((indice-1)*ndof)+1)=0.d0
       endif
       if(bottom_T)BC_fixT(indice)=.true.
       BC_valT(indice)=Temp(indice)
     endif
     if(j.eq.nodi_y)then
       if(top_v.eq.2)then
         BC_fix(((indice-1)*ndof)+2)=.true.
         BC_val(((indice-1)*ndof)+2)=0.d0
       elseif(top_v.eq.3)then
         BC_fix(((indice-1)*ndof)+1)=.true.
         BC_val(((indice-1)*ndof)+1)=v_t_x
         BC_fix(((indice-1)*ndof)+2)=.true.
         BC_val(((indice-1)*ndof)+2)=v_t_y
       elseif(top_v.eq.4)then
         BC_fix(((indice-1)*ndof)+2)=.true.
         BC_val(((indice-1)*ndof)+2)=v_t_y
       elseif(left_v.eq.5)then
         BC_fix(((indice-1)*ndof)+1)=.true.
         BC_val(((indice-1)*ndof)+1)=0.d0
       endif
       if(top_T)BC_fixT(indice)=.true.
       BC_valT(indice)=Temp(indice)
     endif
     if(y(indice).ge.(y_max)-aria)then
       BC_fixT(indice)=.true.
       BC_valT(indice)=Temp(indice)
     endif
   enddo
 enddo

 end subroutine BC

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Create_markers(file_world,elementi,marcatori,MARKERS_DISTRIBUTION,init_num_mat,xmin_elem,ymin_elem,deltax,deltay,&
 y_min,y_max,thick_air,n_marc,x_marc,y_marc,type_marc,melt,W_b,W_m,W_f,mark_elem_var,F_v,F_p,ndof,eps_v,eps_p)

 Implicit none

 character(len=50) :: output_dir='../../doc/manual/'//C_NULL_CHAR
 logical(1) :: has_output_dir=.false.
 integer :: i,j,k,ii,jj,nx,length
 integer*8 :: random_number_seed=1.0
 double precision :: xm,ym,composition
 character(len=:), allocatable :: file_name
 double precision, dimension(:), allocatable :: xmark,ymark
 double precision, parameter :: depth=1.D-04
 character(len=*), intent(in) :: file_world
 integer, intent(in) :: elementi,MARKERS_DISTRIBUTION,init_num_mat,marcatori,ndof
 double precision, intent(in) :: xmin_elem(elementi),ymin_elem(elementi),deltax(elementi),deltay(elementi),y_min,y_max,thick_air
 integer, intent(out) :: n_marc(marcatori), type_marc(marcatori),mark_elem_var(elementi)
 double precision, intent(out) :: x_marc(marcatori),y_marc(marcatori),melt(marcatori),W_b(marcatori),W_m(marcatori),W_f(marcatori),&
 F_v(marcatori,ndof,ndof),F_p(marcatori,ndof,ndof),eps_v(marcatori),eps_p(marcatori)

 length=LEN(TRIM(file_world))+20
 allocate(character(length) :: file_name)
 file_name=TRIM(ADJUSTL(file_world))//C_NULL_CHAR
 call create_world(cworld,file_name,has_output_dir,output_dir,random_number_seed)

 k=0
 do i=1,elementi
   if(MARKERS_DISTRIBUTION.eq.1)then
     nx=INT(dsqrt(dble(mark_elem_var(i))))
     allocate(xmark(nx),ymark(nx))
     do j=1,nx
       do jj=1,nx
         if(j.eq.1)then
           xmark(j)=xmin_elem(i)+deltax(i)/(nx*2)
         else
           xmark(j)=xmark(j-1)+deltax(i)/nx
         endif
         if(jj.eq.1)then
           ymark(jj)=ymin_elem(i)+deltay(i)/(nx*2)
         else
           ymark(jj)=ymark(jj-1)+deltay(i)/nx
         endif
         xm=xmark(j); ym=ymark(jj)
         k=k+1
         if(y_max-thick_air-ym.ge.y_min)then
           do ii=1,init_num_mat
             call composition_2d(cworld,xm,depth,y_max-thick_air-ym,ii,composition)
             if(composition.eq.1.d0)then
               n_marc(k)=k; x_marc(k)=xm; y_marc(k)=ym; type_marc(k)=ii
               F_v(k,:,:)=0.d0; F_v(k,1,1)=1.d0; F_v(k,2,2)=1.d0
               F_p(k,:,:)=0.d0; F_p(k,1,1)=1.d0; F_p(k,2,2)=1.d0
               eps_v(k)=0.d0; eps_p(k)=0.d0
               melt(k)=0.d0; W_b(k)=0.d0; W_m(k)=0.d0; W_f(k)=0.d0
             endif
           enddo
         else
           n_marc(k)=k; x_marc(k)=xm; y_marc(k)=ym; type_marc(k)=init_num_mat+1
           F_v(k,:,:)=0.d0; F_v(k,1,1)=1.d0; F_v(k,2,2)=1.d0
           F_p(k,:,:)=0.d0; F_p(k,1,1)=1.d0; F_p(k,2,2)=1.d0
            eps_v(k)=0.d0; eps_p(k)=0.d0
           melt(k)=0.d0; W_b(k)=0.d0; W_m(k)=0.d0; W_f(k)=0.d0
         endif
       enddo
     enddo
     deallocate(xmark,ymark)
   elseif(MARKERS_DISTRIBUTION.eq.2)then
     do j=1,mark_elem_var(i)
       call random_number(xm)
       call random_number(ym)
       xm=(xm*deltax(i))+xmin_elem(i); ym=(ym*deltay(i))+ymin_elem(i)
       k=k+1
       if(y_max-thick_air-ym.ge.y_min)then
         do ii=1,init_num_mat
           call composition_2d(cworld,xm,depth,y_max-thick_air-ym,ii,composition)
           if(composition.eq.1.d0)then
             n_marc(k)=k; x_marc(k)=xm; y_marc(k)=ym; type_marc(k)=ii
             F_v(k,:,:)=0.d0; F_v(k,1,1)=1.d0; F_v(k,2,2)=1.d0
             F_p(k,:,:)=0.d0; F_p(k,1,1)=1.d0; F_p(k,2,2)=1.d0
             eps_v(k)=0.d0; eps_p(k)=0.d0
             melt(k)=0.d0; W_b(k)=0.d0; W_m(k)=0.d0; W_f(k)=0.d0
           endif
         enddo
       else
         n_marc(k)=k; x_marc(k)=xm; y_marc(k)=ym; type_marc(k)=init_num_mat+1
         F_v(k,:,:)=0.d0; F_v(k,1,1)=1.d0; F_v(k,2,2)=1.d0
         F_p(k,:,:)=0.d0; F_p(k,1,1)=1.d0; F_p(k,2,2)=1.d0
         eps_v(k)=0.d0; eps_p(k)=0.d0
         melt(k)=0.d0; W_b(k)=0.d0; W_m(k)=0.d0; W_f(k)=0.d0
       endif
     enddo
   elseif(MARKERS_DISTRIBUTION.eq.3)then
     nx=INT(dsqrt(dble(mark_elem_var(i))))
     allocate(xmark(nx),ymark(nx))
     do j=1,nx
       do jj=1,nx
         if(j.eq.1)then
           xmark(j)=xmin_elem(i)+deltax(i)/(nx*2)
         else
           xmark(j)=xmark(j-1)+deltax(i)/nx
         endif
         if(jj.eq.1)then
           ymark(jj)=ymin_elem(i)+deltay(i)/(nx*2)
         else
           ymark(jj)=ymark(jj-1)+deltay(i)/nx
         endif
         call random_number(xm)
         call random_number(ym)
         xm=xmark(j)+((xm-0.5D0)*(deltax(i)/(nx*2))); ym=ymark(jj)+((ym-0.5D0)*(deltay(i)/(nx*2)))
         k=k+1
         if(y_max-thick_air-ym.ge.y_min)then
           do ii=1,init_num_mat
             call composition_2d(cworld,xm,depth,y_max-thick_air-ym,ii,composition)
             if(composition.eq.1.d0)then
               n_marc(k)=k; x_marc(k)=xm; y_marc(k)=ym; type_marc(k)=ii
               F_v(k,:,:)=0.d0; F_v(k,1,1)=1.d0; F_v(k,2,2)=1.d0
               F_p(k,:,:)=0.d0; F_p(k,1,1)=1.d0; F_p(k,2,2)=1.d0
               eps_v(k)=0.d0; eps_p(k)=0.d0
               melt(k)=0.d0; W_b(k)=0.d0; W_m(k)=0.d0; W_f(k)=0.d0
             endif
           enddo
         else
           n_marc(k)=k; x_marc(k)=xm; y_marc(k)=ym; type_marc(k)=init_num_mat+1
           F_v(k,:,:)=0.d0; F_v(k,1,1)=1.d0; F_v(k,2,2)=1.d0
           F_p(k,:,:)=0.d0; F_p(k,1,1)=1.d0; F_p(k,2,2)=1.d0
           eps_v(k)=0.d0; eps_p(k)=0.d0
           melt(k)=0.d0; W_b(k)=0.d0; W_m(k)=0.d0; W_f(k)=0.d0
         endif
       enddo
     enddo
     deallocate(xmark,ymark)
   endif
 enddo
 close(1)
 call release_world(cworld)

 end subroutine Create_Markers

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Write_markers(file_marc,x_marc,y_marc,n_marc,type_marc,marcatori,W_b,W_f,melt_fraction,W_m,ndof,F_v,F_p,eps_v,eps_p)

 use netcdf
 Implicit none

 integer :: ncid,dim_marc,ierr,idn,xn,yn,tyn,wbn,wfn,wmn,mn,dim_i,fvn,fpn,evn,epn
 character(len=*), intent(in) :: file_marc
 integer, intent(in) :: marcatori,n_marc(marcatori),type_marc(marcatori),ndof
 double precision, intent(in) :: x_marc(marcatori),y_marc(marcatori),W_m(marcatori),W_b(marcatori),W_f(marcatori),&
 melt_fraction(marcatori),F_v(marcatori,ndof,ndof),F_p(marcatori,ndof,ndof),eps_v(marcatori),eps_p(marcatori)

 ierr=nf90_create(file_marc,OR(NF90_CLOBBER,NF90_NETCDF4),ncid);call check(ierr)

 ierr=nf90_def_dim(ncid,'Markers',marcatori,dim_marc);call check(ierr)

 ierr=nf90_def_dim(ncid,'Number degree of freedom',ndof,dim_i);call check(ierr)

 ierr=nf90_def_var(ncid,'id',NF90_INT,dim_marc,idn);call check(ierr)
 ierr=nf90_put_att(ncid,idn,"units","-");call check(ierr)
 ierr=nf90_put_att(ncid,idn,"long_name","Marker ID"); call check(ierr)
 ierr=nf90_def_var(ncid,'X_marc',NF90_DOUBLE,dim_marc,xn);call check(ierr)
 ierr=nf90_put_att(ncid,xn,"units","m");call check(ierr)
 ierr=nf90_put_att(ncid,xn,"long_name","Marker coordinate X"); call check(ierr)
 ierr=nf90_def_var(ncid,'Y_marc',NF90_DOUBLE,dim_marc,yn);call check(ierr)
 ierr=nf90_put_att(ncid,yn,"units","m");call check(ierr)
 ierr=nf90_put_att(ncid,yn,"long_name","Marker coordinate Y"); call check(ierr)
 ierr=nf90_def_var(ncid,'type',NF90_INT,dim_marc,tyn);call check(ierr)
 ierr=nf90_put_att(ncid,tyn,"units","-");call check(ierr)
 ierr=nf90_put_att(ncid,tyn,"long_name","Material"); call check(ierr)
 ierr=nf90_def_var(ncid,'melt',NF90_DOUBLE,dim_marc,mn);call check(ierr)
 ierr=nf90_put_att(ncid,mn,"units","%");call check(ierr)
 ierr=nf90_put_att(ncid,mn,"long_name","Melt fraction"); call check(ierr)
 ierr=nf90_def_var(ncid,'W_b',NF90_DOUBLE,dim_marc,wbn);call check(ierr)
 ierr=nf90_put_att(ncid,wbn,"units","%");call check(ierr)
 ierr=nf90_put_att(ncid,wbn,"long_name","Bound water"); call check(ierr)
 ierr=nf90_def_var(ncid,'W_f',NF90_DOUBLE,dim_marc,wfn);call check(ierr)
 ierr=nf90_put_att(ncid,wfn,"units","%");call check(ierr)
 ierr=nf90_put_att(ncid,wfn,"long_name","Free water"); call check(ierr)
 ierr=nf90_def_var(ncid,'W_m',NF90_DOUBLE,dim_marc,wmn);call check(ierr)
 ierr=nf90_put_att(ncid,wmn,"units","%");call check(ierr)
 ierr=nf90_put_att(ncid,wmn,"long_name","Melt water"); call check(ierr)
 ierr=nf90_def_var(ncid,'eps_v',NF90_DOUBLE,dim_marc,evn);call check(ierr)
 ierr=nf90_put_att(ncid,evn,"units","-");call check(ierr)
 ierr=nf90_put_att(ncid,evn,"long_name","Viscous strain (weakening)"); call check(ierr)
 ierr=nf90_def_var(ncid,'eps_p',NF90_DOUBLE,dim_marc,epn);call check(ierr)
 ierr=nf90_put_att(ncid,epn,"units","-");call check(ierr)
 ierr=nf90_put_att(ncid,epn,"long_name","Plastic strain (weakening)"); call check(ierr)

 ierr=nf90_def_var(ncid,'F_v',NF90_DOUBLE,(/dim_marc,dim_i,dim_i/),fvn);call check(ierr)
 ierr=nf90_put_att(ncid,fvn,"units","-");call check(ierr)
 ierr=nf90_put_att(ncid,fvn,"long_name","Viscous deformation gradient"); call check(ierr)
 ierr=nf90_def_var(ncid,'F_p',NF90_DOUBLE,(/dim_marc,dim_i,dim_i/),fpn);call check(ierr)
 ierr=nf90_put_att(ncid,fpn,"units","-");call check(ierr)
 ierr=nf90_put_att(ncid,fpn,"long_name","Plastic deformation gradient"); call check(ierr)

 ierr = nf90_enddef(ncid);call check(ierr)

 ierr=nf90_put_var(ncid,idn,n_marc);call check(ierr)
 ierr=nf90_put_var(ncid,xn,x_marc);call check(ierr)
 ierr=nf90_put_var(ncid,yn,y_marc);call check(ierr)
 ierr=nf90_put_var(ncid,tyn,type_marc);call check(ierr)
 ierr=nf90_put_var(ncid,wbn,W_b);call check(ierr)
 ierr=nf90_put_var(ncid,wfn,W_f);call check(ierr)
 ierr=nf90_put_var(ncid,wmn,W_m);call check(ierr)
 ierr=nf90_put_var(ncid,evn,eps_v);call check(ierr)
 ierr=nf90_put_var(ncid,epn,eps_p);call check(ierr)
 ierr=nf90_put_var(ncid,mn,melt_fraction);call check(ierr)

 ierr=nf90_put_var(ncid,fvn,F_v);call check(ierr)
 ierr=nf90_put_var(ncid,fpn,F_p);call check(ierr)

 ierr=nf90_close(ncid);call check(ierr)

 end subroutine Write_markers

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Read_markers(file_marc,x_marc,y_marc,n_marc,type_marc,marcatori,W_b,W_f,melt_fraction,W_m,ndof,F_v,F_p,eps_v,eps_p)

 use netcdf
 Implicit none

 integer :: ncid,varid,ierr
 character(len=*), intent(in) :: file_marc
 integer, intent(in) :: marcatori,ndof
 integer, intent(out) :: n_marc(marcatori),type_marc(marcatori)
 double precision, intent(out) :: x_marc(marcatori),y_marc(marcatori),W_m(marcatori),W_b(marcatori),W_f(marcatori),&
 melt_fraction(marcatori),F_v(marcatori,ndof,ndof),F_p(marcatori,ndof,ndof),eps_v(marcatori),eps_p(marcatori)

 ierr=nf90_open(file_marc,NF90_NOWRITE,ncid);call check(ierr)

 ierr=nf90_inq_varid(ncid,"id",varid);call check(ierr)
 ierr=nf90_get_var(ncid,varid,n_marc);call check(ierr)
 ierr=nf90_inq_varid(ncid,"X_marc",varid);call check(ierr)
 ierr=nf90_get_var(ncid,varid,x_marc);call check(ierr)
 ierr=nf90_inq_varid(ncid,"Y_marc",varid);call check(ierr)
 ierr=nf90_get_var(ncid,varid,y_marc);call check(ierr)
 ierr=nf90_inq_varid(ncid,"type",varid);call check(ierr)
 ierr=nf90_get_var(ncid,varid,type_marc);call check(ierr)
 ierr=nf90_inq_varid(ncid,"melt",varid);call check(ierr)
 ierr=nf90_get_var(ncid,varid,melt_fraction);call check(ierr)
 ierr=nf90_inq_varid(ncid,"W_b",varid);call check(ierr)
 ierr=nf90_get_var(ncid,varid,W_b);call check(ierr)
 ierr=nf90_inq_varid(ncid,"W_f",varid);call check(ierr)
 ierr=nf90_get_var(ncid,varid,W_f);call check(ierr)
 ierr=nf90_inq_varid(ncid,"W_m",varid);call check(ierr)
 ierr=nf90_get_var(ncid,varid,W_m);call check(ierr)
 ierr=nf90_inq_varid(ncid,"F_v",varid);call check(ierr)
 ierr=nf90_get_var(ncid,varid,F_v);call check(ierr)
 ierr=nf90_inq_varid(ncid,"F_p",varid);call check(ierr)
 ierr=nf90_get_var(ncid,varid,F_p);call check(ierr)
 ierr=nf90_inq_varid(ncid,"eps_v",varid);call check(ierr)
 ierr=nf90_get_var(ncid,varid,eps_v);call check(ierr)
 ierr=nf90_inq_varid(ncid,"eps_p",varid);call check(ierr)
 ierr=nf90_get_var(ncid,varid,eps_p);call check(ierr)
 ierr=nf90_close(ncid);call check(ierr)

 end subroutine Read_markers

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Composizione(elementi,nodi,nodi_elem,connessioni,x,y,elem_x,elem_y,xm,ym,em,x_min,x_max,y_min,y_max,larghezza,altezza,&
 free_surface,colonna,riga,layer_x,layer_y,n_elem_x,n_elem_y,thick_x,thick_y,depth)

 Implicit none

 integer :: i,tot,em_h
 double precision :: ymin,ymax,thick_tot,y_el
 logical, intent(in) :: free_surface
 integer, intent(in) :: nodi_elem,elem_x,elem_y,elementi,connessioni(elementi,nodi_elem),nodi,layer_x,layer_y,n_elem_x(layer_x),&
 n_elem_y(layer_y)
 double precision, intent(in) :: larghezza,altezza,x(nodi),y(nodi),x_min,x_max,y_min,y_max,xm,ym,thick_x(layer_x),thick_y(layer_y)
 integer, intent(out) :: em,colonna,riga
 double precision, intent(out) :: depth

 em=0
 if((xm.ge.x_min).and.(xm.le.x_max))then
   if(layer_x.eq.1)then
     colonna=INT((xm/larghezza)*elem_x)+1
   else
     tot=0; thick_tot=0.d0
     do i=1,layer_x
       if(xm.ge.thick_tot.and.xm.lt.thick_tot+thick_x(i))then
        colonna=INT(((xm-thick_tot)/thick_x(i))*n_elem_x(i))+1+tot
        exit
       endif
       tot=tot+n_elem_x(i); thick_tot=thick_tot+thick_x(i)
     enddo
   endif
   if(colonna.gt.elem_x)colonna=elem_x
   if(free_surface)then
     do i=1,elem_y
       ymin=(y(connessioni(elem_x*(i-1)+colonna,2))-y(connessioni(elem_x*(i-1)+colonna,1)))*&
            ((xm-x(connessioni(elem_x*(i-1)+colonna,1)))/(x(connessioni(elem_x*(i-1)+colonna,2))-&
            x(connessioni(elem_x*(i-1)+colonna,1))))+y(connessioni(elem_x*(i-1)+colonna,1))
       ymax=(y(connessioni(elem_x*(i-1)+colonna,4))-y(connessioni(elem_x*(i-1)+colonna,3)))*&
            ((xm-x(connessioni(elem_x*(i-1)+colonna,3)))/(x(connessioni(elem_x*(i-1)+colonna,4))-&
            x(connessioni(elem_x*(i-1)+colonna,3))))+y(connessioni(elem_x*(i-1)+colonna,3))
       if(ym.ge.ymin.and.ym.le.ymax)then
         em=elem_x*(i-1)+colonna
         exit
       endif
     enddo
   elseif(.not.free_surface.and.layer_y.eq.1)then
     if((ym.ge.y_min).and.(ym.le.y_max))then
       riga=INT((ym/altezza)*elem_y)+1
       if(riga.gt.elem_y)riga=elem_y
       em=elem_x*(riga-1)+colonna
     endif
   elseif(.not.free_surface.and.layer_y.gt.1)then
     if((ym.ge.y_min).and.(ym.le.y_max))then
       tot=0; thick_tot=0.d0
       do i=1,layer_y
         if(ym.ge.thick_tot.and.ym.lt.thick_tot+thick_y(i))then
          riga=INT(((ym-thick_tot)/thick_y(i))*n_elem_y(i))+1+tot
          exit
         endif
         tot=tot+n_elem_y(i); thick_tot=thick_tot+thick_y(i)
       enddo
       if(riga.gt.elem_y)riga=elem_y
       em=elem_x*(riga-1)+colonna
     endif
   endif
 endif
 em_h=elem_x*(elem_y-1)+colonna
 if(em.ne.0)then
   y_el=(y(connessioni(em_h,4))-y(connessioni(em_h,3)))*((xm-x(connessioni(em_h,3)))/(x(connessioni(em_h,4))-&
         x(connessioni(em_h,3))))+y(connessioni(em_h,3))
   depth=y_el-ym
 else
   depth=0.d0
 endif

 end subroutine Composizione

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Files_phase_changes(ph_maps,DIR_ph_changes,ph_points_P,ph_points_T,rho_ph,cp_ph,alpha_ph,maxTph,maxPph,minTph,minPph)

 Implicit none

 integer :: i,j,ios,n,start,col,col_p,col_T,col_ph,col_density,col_cp,col_alpha,all_data,ii,jj,rows,iii,jjj
 character(len=8192) :: line
 character(len=256) :: field,phase,clean
 double precision :: T_old,T_tmp
 logical, dimension(:), allocatable :: data_phase
 double precision, dimension(:,:), allocatable :: Tph,Pph,data
 character(len=*), intent(in) :: ph_maps,DIR_ph_changes
 integer, intent(out) :: ph_points_P,ph_points_T
 double precision, intent(out) :: maxTph,maxPph,minTph,minPph
 double precision, dimension(:,:), allocatable, intent(out) :: rho_ph,cp_ph,alpha_ph

 open(unit=1,file=TRIM(DIR_ph_changes)//'/'//TRIM(ph_maps),status='old',iostat=ios)
 read(1,'(A)',iostat=ios)line

 n=len_trim(line)
 start=1
 col=1; col_p=0; col_T=0; col_ph=0; col_density=0; col_cp=0; col_alpha=0

 do i=1,n+1
   if(i.le.n)then
      if(line(i:i).ne.',')cycle
   endif
   field = ''
   if(i.gt.start)field=adjustl(line(start:i-1))
   if(trim(field).eq.'P[kbar]')then
      col_p=col
   endif
   if(trim(field).eq.'T[°C]')then
      col_T=col
   endif
   if(trim(field).eq.'phase')then
      col_ph=col
   endif
   if(trim(field).eq.'density[kg/m3]')then
      col_density=col
   endif
   if(trim(field).eq.'heatCapacity[J/kg/K]')then
      col_cp=col
   endif
   if(trim(field).eq.'alpha[1/K]')then
      col_alpha=col
   endif
   col=col+1
   start=i+1
 enddo
 all_data=max(col_p,col_T,col_ph,col_density,col_cp,col_alpha)
 i=0
 do
   i=i+1
   read(1,*,iostat=ios)
   if(ios.ne.0)exit
 enddo
 rows=i-1
 allocate(data(rows,all_data),data_phase(rows))
 rewind(1)

 read(1,*)
 ii=0; j=0; jj=0; T_old=0.d0; data_phase=.false.
 do jj=1,rows
   read(1,'(A)',iostat=ios)line
   n=len_trim(line)
   start=1
   col=1
   do i=1,n+1
     if(i.le.n)then
         if(line(i:i).ne.',')cycle
     endif
     field = ''
     if(i.gt.start)field=adjustl(line(start:i-1))
     if(col.eq.col_ph)read(field,*,iostat=ios)phase
     if(col.eq.col_T)read(field,*,iostat=ios)data(jj,col_T)
     if(col.eq.col_p)read(field,*,iostat=ios)data(jj,col_p)
     if(col.eq.col_density)read(field,*,iostat=ios)data(jj,col_density)
     if(col.eq.col_cp)then
       clean=''
       jjj=0
       do iii=1,len_trim(field)
         if(field(iii:iii).eq.'['.or.field(iii:iii).eq.']')cycle
         jjj=jjj+1
         clean(jjj:jjj)=field(iii:iii)
       enddo
       read(clean,*,iostat=ios)data(jj,col_cp)
     endif
     if(col.eq.col_alpha)then
       clean=''
       jjj=0
       do iii=1,len_trim(field)
         if(field(iii:iii).eq.'['.or.field(iii:iii).eq.']')cycle
         jjj=jjj+1
         clean(jjj:jjj)=field(iii:iii)
       enddo
       read(clean,*,iostat=ios)data(jj,col_alpha)
     endif
     col=col+1
     start=i+1
   enddo
   if(trim(phase).eq.'system')then
     ii=ii+1
     data_phase(jj)=.true.
   endif
   if(data(jj,col_T).ne.T_old)j=j+1
   T_old=data(jj,col_T)
 enddo
 ph_points_P=int(ii/j); ph_points_T=j
 close(1)

 allocate(Tph(ph_points_T,ph_points_P),Pph(ph_points_T,ph_points_P),rho_ph(ph_points_T,ph_points_P),cp_ph(ph_points_T,ph_points_P),&
 alpha_ph(ph_points_T,ph_points_P))
 j=0; ii=0; T_old=0.d0
 do i=1,rows
   if(data(i,col_T).ne.T_old)then
     j=j+1
     ii=0
   endif
   T_old=data(i,col_T)
   if(data_phase(i))then
     ii=ii+1
     Tph(j,ii)=data(i,col_T); Pph(j,ii)=data(i,col_p)
     rho_ph(j,ii)=data(i,col_density); cp_ph(j,ii)=data(i,col_cp); alpha_ph(j,ii)=data(i,col_alpha)
   endif
 enddo
 Pph=Pph*1.d08; Tph=Tph+273.15d0
 maxTph=maxval(Tph); maxPph=maxval(Pph); minTph=minval(Tph); minPph=minval(Pph)

 end subroutine Files_phase_changes

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Initial_PT(elementi,nodi_elem,nodi,x,y,connessioni,Temp,Telem,x_elem,y_elem,elem_x,elem_y,dx,dy,Dens,p_elem,Press_0,&
 Rhoref,Tref,Ra,Rc,p_initial_n,phase_changes)

 Implicit none

 integer :: i,j,indice
 double precision :: p_c(elem_x),counter(nodi),DTemp(elementi)
 logical, intent(in) :: phase_changes
 integer, intent(in) :: elementi,nodi_elem,nodi,elem_x,elem_y,connessioni(elementi,nodi_elem)
 double precision, intent(in) :: Press_0,Dens(elementi),dx(elementi),dy(elementi),Tref,Ra,Rc,x(nodi),y(nodi),Temp(nodi),Rhoref
 double precision, intent(out) :: p_elem(elementi),p_initial_n(nodi),x_elem(elementi),y_elem(elementi),Telem(elementi)

 x_elem=0.d0; y_elem=0.d0; Telem=0.d0; N=0.25D0
 do i=1,elementi
   do j=1,nodi_elem
     x_elem(i)=x_elem(i)+x(connessioni(i,j))*N(j)
     y_elem(i)=y_elem(i)+y(connessioni(i,j))*N(j)
     Telem(i)=Telem(i)+Temp(connessioni(i,j))*N(j)
   enddo
 enddo
 DTemp=Telem-Tref
 if(phase_changes)DTemp=0.d0
 do j=elem_y,1,-1
   do i=1,elem_x
     indice=elem_x*(j-1)+i
     if(j.eq.elem_y)then
       p_c(i)=Press_0+dabs(Dens(indice)*Rc-DTemp(indice)*Ra)*dy(indice)
       p_elem(indice)=Press_0+dabs(Dens(indice)*Rc-DTemp(indice)*Ra)*dy(indice)/2.d0
     else
       p_elem(indice)=p_c(i)+dabs(Dens(indice)*Rc-DTemp(indice)*Ra)*dy(indice)/2.d0
       p_c(i)=p_c(i)+dabs(Dens(indice)*Rc-DTemp(indice)*Ra)*dy(indice)
     endif
   enddo
 enddo

 counter=0.d0; p_initial_n=0.d0
 do j=1,elem_y
   do i=1,elem_x
     indice=elem_x*(j-1)+i
     do k=1,nodi_elem
       p_initial_n(connessioni(indice,k))=p_initial_n(connessioni(indice,k))+(p_elem(indice)+dabs(Dens(indice)*&
                                          Rc-DTemp(indice)*Ra)*dy(indice)/2.d0)*dx(indice)*dy(indice)
       counter(connessioni(indice,k))=counter(connessioni(indice,k))+dx(indice)*dy(indice)
     enddo
   enddo
 enddo
 p_initial_n=p_initial_n/counter

 end subroutine Initial_PT

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Elemental_properties(C,Cp_marc,Rho_marc,alpha_marc,Rho_melt,Cp_melt,alpha_melt,Rho_M,Hr_M,Kc_M,Rhoref,Cpref,Kcref,&
 RhoC,Rho,Cp,alpha,Hr,Kc,melt_fraction,alpharef,Href,e1t_p,e1t_v,eps1_p_elem,eps1_v_elem,melt_elem,W_b,w_b_elem,radio_exp,y_hr,&
 depth,theta_visc,theta_plast,theta_p_elem,theta_v_elem,e2t_p,e2t_v,eps2_p_elem,eps2_v_elem,theta_rv,theta_rp,theta_rv_elem,&
 theta_rp_elem)

 Implicit none

 double precision :: Rho_sm,Cp_sm,alpha_sm,Hr_y
 logical, intent(in) :: radio_exp
 integer, intent(in) :: C
 double precision, intent(in) :: melt_fraction,Cp_marc,Rho_marc,alpha_marc,Rho_melt,Cp_melt,alpha_melt,Rho_M,Hr_M,Kc_M,Rhoref,&
 Cpref,Kcref,alpharef,Href,e1t_p,e1t_v,W_b,y_hr,theta_visc,theta_plast,e2t_p,e2t_v,theta_rv,theta_rp
 
 double precision, intent(out) :: depth
 double precision, intent(inout) :: RhoC,Rho,Cp,alpha,Hr,Kc,eps1_p_elem,eps1_v_elem,melt_elem,w_b_elem,theta_p_elem,theta_v_elem,&
 eps2_p_elem,eps2_v_elem,theta_rp_elem,theta_rv_elem

 Rho_sm=Rho_M*(1.d0-melt_fraction)+Rho_melt*melt_fraction
 RhoC=RhoC+(Rho_sm/dble(C))
 Rho_sm=Rho_marc*(1.d0-melt_fraction)+Rho_melt*melt_fraction
 Rho=Rho+(Rho_sm/dble(C))/Rhoref
 Cp_sm=Cp_marc*(1.d0-melt_fraction)+Cp_melt*melt_fraction
 Cp=Cp+(Cp_sm/dble(C))/Cpref
 alpha_sm=alpha_marc*(1.d0-melt_fraction)+alpha_melt*melt_fraction
 alpha=alpha+(alpha_sm/dble(C))/alpharef
 if(radio_exp)then
   Hr_y=Hr_M*dexp(-depth/y_hr)
 else
   Hr_y=Hr_M
 endif
 Hr=Hr+((Hr_y/Rho_M)/dble(C))/Href
 Kc=Kc+(Kc_M/dble(C))/Kcref
 eps1_p_elem=eps1_p_elem+(e1t_p/dble(C)); eps1_v_elem=eps1_v_elem+(e1t_v/dble(C))
 eps2_p_elem=eps2_p_elem+(e2t_p/dble(C)); eps2_v_elem=eps2_v_elem+(e2t_v/dble(C))
 melt_elem=melt_elem+(melt_fraction/dble(C))
 w_b_elem=w_b_elem+(W_b/dble(C))
 theta_p_elem=theta_p_elem+(theta_plast/dble(C)); theta_v_elem=theta_v_elem+(theta_visc/dble(C))
 theta_rp_elem=theta_rp_elem+(theta_rp/dble(C)); theta_rv_elem=theta_rv_elem+(theta_rv/dble(C))

 end subroutine Elemental_properties

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Matrici(ngauss,ndof,nodi_elem,elementi,nodi,connessioni,x,y,ielem,ig,B,D_mu,D_l,dvolu,N,Np,dC,nodi_elemP,Npm,&
 element_type,xg,yg)

 Implicit none

 integer :: i
 double precision :: posgp(ndof,ngauss),weigp(ngauss),dNst(nodi_elem,ndof),jacob_inv(ndof,ndof),detJ,jacob(ndof,ndof),&
 coord(ndof,nodi_elem),Np(nodi_elemP),bubble,dbubble_s,dbubble_t
 integer, intent(in) :: ig,ngauss,ndof,nodi_elem,ielem,elementi,connessioni(elementi,nodi_elem),nodi,nodi_elemP,element_type
 double precision, intent(in) :: x(nodi),y(nodi)
 double precision, intent(out) :: N(nodi_elem),D_mu(3,3),D_l(3,3),dC(nodi_elem,ndof),dvolu,B(ndof+1,nodi_elem*ndof),&
 Npm(3,nodi_elemP),xg,yg

 if(ngauss.eq.4)then
   posgp=RESHAPE((/-(dsqrt(3.d0)/3.d0),-(dsqrt(3.d0)/3.d0),-(dsqrt(3.d0)/3.d0),(dsqrt(3.d0)/3.d0),&
                (dsqrt(3.d0)/3.d0),-(dsqrt(3.d0)/3.d0),(dsqrt(3.d0)/3.d0),(dsqrt(3.d0)/3.d0)/),SHAPE=(/2,4/))
   weigp=(/1.d0,1.d0,1.d0,1.d0/)
 elseif(ngauss.eq.1)then
   posgp=0.d0; weigp=4.d0
 endif

 if(element_type.eq.1)then
   Np=1.d0
 elseif(element_type.eq.2.or.element_type.eq.3)then
   Np=(/0.25D0*(1.d0-posgp(1,ig))*(1.d0-posgp(2,ig)),0.25D0*(1.d0+posgp(1,ig))*(1.d0-posgp(2,ig)),&
        0.25D0*(1.d0+posgp(1,ig))*(1.d0+posgp(2,ig)),0.25D0*(1.d0-posgp(1,ig))*(1.d0+posgp(2,ig))/)
 endif
 Npm(1,:)=Np(:); Npm(2,:)=Np(:); Npm(3,:)=0.d0

 if(element_type.eq.1)then
   N=(/0.25D0*(1.d0-posgp(1,ig))*(1.d0-posgp(2,ig)),0.25D0*(1.d0+posgp(1,ig))*(1.d0-posgp(2,ig)),&
       0.25D0*(1.d0+posgp(1,ig))*(1.d0+posgp(2,ig)),0.25D0*(1.d0-posgp(1,ig))*(1.d0+posgp(2,ig))/)

   dNst=RESHAPE((/-0.25D0*(1.d0-posgp(2,ig)),0.25D0*(1.d0-posgp(2,ig)),0.25D0*(1.d0+posgp(2,ig)),&
                  -0.25D0*(1.d0+posgp(2,ig)),-0.25D0*(1.d0-posgp(1,ig)),-0.25D0*(1.d0+posgp(1,ig)),&
                   0.25D0*(1.d0+posgp(1,ig)),0.25D0*(1.d0-posgp(1,ig))/),SHAPE=(/4,2/))
 elseif(element_type.eq.2)then
   bubble=(1.d0+((posgp(1,ig)+posgp(2,ig))/4.d0))*(1.d0-posgp(1,ig)**2)*(1.d0-posgp(2,ig)**2)
   N=(/0.25D0*(1.d0-posgp(1,ig))*(1.d0-posgp(2,ig))-0.25D0*bubble,0.25D0*(1.d0+posgp(1,ig))*(1.d0-posgp(2,ig))-0.25D0*bubble,&
       0.25D0*(1.d0+posgp(1,ig))*(1.d0+posgp(2,ig))-0.25D0*bubble,0.25D0*(1.d0-posgp(1,ig))*(1.d0+posgp(2,ig))-0.25D0*bubble,&
       bubble/)

   dbubble_s=0.25D0*(1.d0-posgp(2,ig)**2)*(1.d0-8.d0*posgp(1,ig)-3.d0*posgp(1,ig)**2-2.d0*posgp(1,ig)*posgp(2,ig))
   dbubble_t=0.25D0*(1.d0-posgp(1,ig)**2)*(1.d0-8.d0*posgp(2,ig)-3.d0*posgp(2,ig)**2-2.d0*posgp(1,ig)*posgp(2,ig))
   dNst=RESHAPE((/-0.25D0*(1.d0-posgp(2,ig))-0.25D0*dbubble_s,0.25D0*(1.d0-posgp(2,ig))-0.25D0*dbubble_s,0.25D0*(1.d0+posgp(2,ig))&
                  -0.25D0*dbubble_s,-0.25D0*(1.d0+posgp(2,ig))-0.25D0*dbubble_s,dbubble_s,-0.25D0*(1.d0-posgp(1,ig))-0.25D0*&
                  dbubble_t,-0.25D0*(1.d0+posgp(1,ig))-0.25D0*dbubble_t,0.25D0*(1.d0+posgp(1,ig))-0.25D0*dbubble_t,0.25D0*&
                  (1.d0-posgp(1,ig))-0.25D0*dbubble_t,dbubble_t/),SHAPE=(/5,2/))      
 elseif(element_type.eq.3)then
   N=(/0.25D0*(1.d0-posgp(1,ig))*(1.d0-posgp(2,ig)),0.25D0*(1.d0+posgp(1,ig))*(1.d0-posgp(2,ig)),&
       0.25D0*(1.d0+posgp(1,ig))*(1.d0+posgp(2,ig)),0.25D0*(1.d0-posgp(1,ig))*(1.d0+posgp(2,ig))/)

   dNst=RESHAPE((/-0.25D0*(1.d0-posgp(2,ig)),0.25D0*(1.d0-posgp(2,ig)),0.25D0*(1.d0+posgp(2,ig)),&
                  -0.25D0*(1.d0+posgp(2,ig)),-0.25D0*(1.d0-posgp(1,ig)),-0.25D0*(1.d0+posgp(1,ig)),&
                   0.25D0*(1.d0+posgp(1,ig)),0.25D0*(1.d0-posgp(1,ig))/),SHAPE=(/4,2/))       
 endif
       
 xg=0.d0; yg=0.d0
 do i=1,nodi_elem
   xg=xg+N(i)*x(connessioni(ielem,i)); yg=yg+N(i)*y(connessioni(ielem,i))
   coord(1,i)=x(connessioni(ielem,i)); coord(2,i)=y(connessioni(ielem,i))
 enddo

 jacob=matmul(coord,dNst)
 detJ=jacob(1,1)*jacob(2,2)-jacob(1,2)*jacob(2,1)

 if(detJ.le.0.0) then
   print *,'DETERminANTE JACOBIANO NON POSITIVO PER ELEMENTO',ielem
   stop
 endif

 jacob_inv=RESHAPE((/jacob(2,2)/detJ,-jacob(2,1)/detJ,-jacob(1,2)/detJ,jacob(1,1)/detJ/),SHAPE=(/2,2/))
 dvolu=detJ*weigp(ig)
 dC=matmul(dNst,jacob_inv)

 D_mu=RESHAPE((/2.d0,0.d0,0.d0,0.d0,2.d0,0.d0,0.d0,0.d0,1.d0/),SHAPE=(/3,3/))
! D_mu=RESHAPE((/4.d0/3.d0,-2.d0/3.d0,0.d0,-2.d0/3.d0,4.d0/3.d0,0.d0,0.d0,0.d0,1.d0/),SHAPE=(/3,3/))
 D_l=RESHAPE((/1.d0,1.d0,0.d0,1.d0,1.d0,0.d0,0.d0,0.d0,0.d0/),SHAPE=(/3,3/))

 B=0.d0
 do i=1,nodi_elem*ndof,2
   B(1,i)=dC((i+1)/2,1)
 enddo
 do i=2,nodi_elem*ndof,2
   B(2,i)=dC((i+1)/2,2)
 enddo
 do i=1,nodi_elem*ndof,2
   B(3,i)=dC((i+1)/2,2)
 enddo
 do i=2,nodi_elem*ndof,2
   B(3,i)=dC((i+1)/2,1)
 enddo

 end subroutine Matrici

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine G_matrix(element_type,ndof,elementi,connessioni,connessioniP,nodiP,nodi_elem,nodi_elemP,nodi_x,nodi_y,COLIND,RWPTR,NZ)

 Implicit none

 logical :: vec(nodi)
 integer :: i,j,k,ii,jj,counter,xi,yi,indice_e,indice_n,conn
 integer, intent(in) :: element_type,ndof,nodiP,nodi_elem,nodi_elemP,elementi,connessioni(elementi,nodi_elem),&
 connessioniP(elementi,nodi_elemP),nodi_x,nodi_y
 integer, intent(out) :: RWPTR(nodiP+1),NZ
 integer, dimension(:), allocatable, intent(out) :: COLIND

 if(element_type.eq.1)then
   NZ=nodi_elem*ndof*nodiP
 elseif(element_type.eq.2)then
   NZ=2*(20+(2*(nodi_x-2)+2*(nodi_y-2))*8+(nodi_x-2)*(nodi_y-2)*13)
 elseif(element_type.eq.3)then
   NZ=2*(36+(2*(nodi_x-2)+2*(nodi_y-2))*15+(nodi_x-2)*(nodi_y-2)*25)
 endif
 allocate(COLIND(NZ))

 counter=1
 if(element_type.eq.1)then
   do i=1,nodiP
     RWPTR(i)=counter
     do j=1,nodi_elem
       do k=1,ndof
         COLIND(counter)=ndof*(connessioni(i,j)-1)+k
         counter=counter+1
       enddo
     enddo
   enddo
 elseif(element_type.eq.2)then
   do j=1,nodi_y
     do i=1,nodi_x
       if(i.lt.nodi_x.and.j.lt.nodi_y)then
         indice_e=(nodi_x-1)*(j-1)+i
       elseif(i.eq.nodi_x.and.j.lt.nodi_y)then
         indice_e=(nodi_x-1)*(j-1)+i-1
       elseif(i.lt.nodi_x.and.j.eq.nodi_y)then
         indice_e=(nodi_x-1)*(j-2)+i
       elseif(i.eq.nodi_x.and.j.eq.nodi_y)then
         indice_e=(nodi_x-1)*(j-2)+i-1
       endif
       indice_n=nodi_x*(j-1)+i
       RWPTR(indice_n)=counter
       do jj=-1,1
         do ii=-1,1
           if(j+jj.ge.1.and.j+jj.le.nodi_y.and.i+ii.ge.1.and.i+ii.le.nodi_x)then
             do k=1,ndof
               COLIND(counter)=ndof*(indice_n+ii+nodi_x*jj-1)+k
               counter=counter+1
             enddo
           endif
         enddo
       enddo
       xi=-1; yi=-1
       if(i.eq.nodi_x)xi=0
       if(j.eq.nodi_y)yi=0
       do jj=yi,0
         do ii=xi,0
           if(j+jj.ge.1.and.j+jj.le.nodi_y.and.i+ii.ge.1.and.i+ii.le.nodi_x)then
             do k=1,ndof
               conn=connessioni(indice_e+ii+elem_x*jj,5)
               COLIND(counter)=ndof*(conn-1)+k
               counter=counter+1
             enddo
           endif
         enddo
       enddo
     enddo
   enddo
 endif
 RWPTR(nodiP+1)=NZ+1

 end subroutine G_matrix

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine BC_open(i,j,p,pn1,pn2,dx,dy,nodi_elem,ndof,left_v,right_v,bottom_v,Load)

 Implicit none

 integer, intent(in) :: i,j,nodi_elem,ndof,left_v,right_v,bottom_v
 double precision, intent(in) :: dx,dy,p,pn1,pn2
 double precision, intent(inout) :: Load(nodi_elem*ndof)

 if((left_v.eq.1.or.left_v.eq.5).and.i.eq.1)then
   Load(1)=Load(1)+(dy*p/2.d0)
   Load(7)=Load(7)+(dy*p/2.d0)
 endif
 if((right_v.eq.1.or.right_v.eq.5).and.i.eq.elem_x)then
   Load(3)=Load(3)-(dy*p/2.d0)
   Load(5)=Load(5)-(dy*p/2.d0)
 endif
 if((bottom_v.eq.1.or.bottom_v.eq.5).and.j.eq.1)then
   Load(2)=Load(2)+(dx*pn1/2.d0)
   Load(4)=Load(4)+(dx*pn2/2.d0)
 endif

 end subroutine BC_open

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Stabilization(i,indice,dt,RhoC,K_loc,elementi,elem_y,x,y,connessioni,nodi_elem,nodi,ndof,Rc,theta_stab)

 Implicit none

 double precision :: dS,nx,ny,norm,Tcoeff
 integer, intent(in) :: i,indice,elementi,elem_y,connessioni(elementi,nodi_elem),nodi_elem,nodi,ndof
 double precision, intent(in) :: dt,RhoC(elementi),x(nodi),y(nodi),Rc,theta_stab
 double precision, intent(inout) :: K_loc(nodi_elem*ndof,nodi_elem*ndof)

 if(i.eq.elem_y)then
   dS=dsqrt(((x(connessioni(indice,3))-x(connessioni(indice,4)))**2)+((y(connessioni(indice,3))-y(connessioni(indice,4)))**2))
   nx=y(connessioni(indice,4))-y(connessioni(indice,3))
   ny=x(connessioni(indice,3))-x(connessioni(indice,4))
   norm=dsqrt((nx**2)+(ny**2))
   ny=ny/norm
   Tcoeff=dt*RhoC(indice)*Rc*ny**2*dS*theta_stab
   K_loc(6,6)=K_loc(6,6)-Tcoeff
   K_loc(8,8)=K_loc(8,8)-Tcoeff
 endif

 end subroutine Stabilization

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine BC_fixed(ndof,nodi_elem,nodi,connessioni,elementi,ielem,BC_fix,BC_val,K_loc,Load,G_loc,LoadP,nodi_elemP,penalty)

 Implicit none

 integer :: i,j,k,ii
 double precision :: Kref
 integer, intent(in) :: ndof,nodi_elem,nodi,connessioni(elementi,nodi_elem),elementi,ielem,nodi_elemP
 double precision, intent(in) :: BC_val(ndof*nodi)
 logical, intent(in) :: BC_fix(ndof*nodi),penalty
 double precision, intent(inout) :: Load(ndof*nodi_elem),K_loc(ndof*nodi_elem,ndof*nodi_elem),LoadP(nodi_elemP),&
 G_loc(ndof*nodi_elem,nodi_elemP)

 do i=1,nodi_elem
   ii=connessioni(ielem,i)
   do k=1,ndof
     if(BC_fix((ii-1)*ndof+k))then
       Kref=K_loc((i-1)*ndof+k,(i-1)*ndof+k)
       do j=1,ndof*nodi_elem
         Load(j)=Load(j)-K_loc(j,(i-1)*ndof+k)*BC_val((ii-1)*ndof+k)
         K_loc((i-1)*ndof+k,j)=0.d0
         K_loc(j,(i-1)*ndof+k)=0.d0
       enddo
       K_loc((i-1)*ndof+k,(i-1)*ndof+k)=Kref
       Load((i-1)*ndof+k)=Kref*BC_val((ii-1)*ndof+k)
       if(.not.penalty)then
         do j=1,nodi_elemP
           LoadP(j)=LoadP(j)-G_loc((i-1)*ndof+k,j)*BC_val((ii-1)*ndof+k)
           G_loc((i-1)*ndof+k,j)=0.d0
         enddo
       endif
     endif
   enddo
 enddo

 end subroutine BC_fixed

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine assembla(ndof,nodi_elem,nodi,connessioni,elementi,indice,K_loc,Load,Load_noBC,res_loc,counter,Load_g,res,rhs,stiff,&
 nodi_elemP,LoadP_g,LoadP,G_loc,GT,NZ,penalty,COLIND,RWPTR,nodiP,connessioniP,stiff_d)

 Implicit none

 integer :: ine1,indof1,ill,ilg,ine2,indof2,ikl,j,k,ipg
 logical, intent(in) :: penalty
 integer, intent(in) :: ndof,nodi_elem,nodi,connessioni(elementi,nodi_elem),connessioniP(elementi,nodi_elemP),elementi,indice,&
 nodi_elemP,nodiP,NZ,COLIND(NZ),RWPTR(nodiP+1)
 double precision, intent(in) :: K_loc(ndof*nodi_elem,ndof*nodi_elem),Load(ndof*nodi_elem),Load_noBC(ndof*nodi_elem),&
 res_loc(ndof*nodi_elem),G_loc(ndof*nodi_elem,nodi_elemP),LoadP(nodi_elemP)
 integer, intent(inout) :: counter
 double precision, intent(inout) :: Load_g(ndof*nodi),res(ndof*nodi),rhs(ndof*nodi),stiff(elementi*(nodi_elem*ndof)*&
 (nodi_elem*ndof+1)/2),GT(NZ),LoadP_g(nodiP),stiff_d(nodi*ndof)

 do ine1=1,nodi_elem
   do indof1=1,ndof
     ill=ndof*(ine1-1)+indof1; ilg=ndof*(connessioni(indice,ine1)-1)+indof1
     do ine2=1,nodi_elem
       do indof2=1,ndof
         ikl=ndof*(ine2-1)+indof2
         if(ikl.ge.ill)then
           counter=counter+1
           stiff(counter)=K_loc(ill,ikl)
           if(.not.penalty.and.ikl.eq.ill)stiff_d(ilg)=stiff_d(ilg)+K_loc(ill,ikl)
         endif
       enddo
     enddo
     rhs(ilg)=rhs(ilg)+Load(ill)
     Load_g(ilg)=Load_g(ilg)+Load_noBC(ill)
     res(ilg)=res(ilg)+res_loc(ill)
     if(.not.penalty)then
       do ine2=1,nodi_elemP
         ipg=connessioniP(indice,ine2)
         do k=RWPTR(ipg),RWPTR(ipg+1)-1
           if(COLIND(k).eq.ilg)GT(k)=GT(k)+G_loc(ill,ine2)
         enddo
       enddo
     endif
   enddo
 enddo
 if(.not.penalty)then
   do k=1,nodi_elemP
     ilg=connessioniP(indice,k)
     LoadP_g(ilg)=LoadP_g(ilg)+LoadP(k)
   enddo
 endif

 end subroutine assembla

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine solver_penalty(iproc,nodi,ndof,Vx,Vy,Vel,idV)

 implicit none

 integer :: i
 integer, intent(in) :: iproc,nodi,ndof
 double precision, intent(out) :: Vx(nodi),Vy(nodi),Vel(nodi*ndof)
 type(dmumps_struc)idV

 idV%JOB=6
 call DMUMPS(idV)
 if(iproc.eq.0)then
   do i=1,nodi
     Vx(i)=idV%RHS((i*ndof)-1)
     Vy(i)=idV%RHS(i*ndof)
    enddo
    Vel=idV%RHS
 endif

 end subroutine solver_penalty

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine solver_uzawa_pcg(iproc,nodi,nodiP,ndof,Vx,Vy,Vel,Press,LoadP_g,tolM,iterM,idV,pre_cond)

 implicit none

 integer :: i,j,iu,counter
 double precision :: alpha_k,beta_k,norm_rk,norm_r0,qk(nodiP),rk(nodiP),rk1(nodiP),pk(nodi*ndof),Hk(nodi*ndof),M1(NZ),zk(nodiP),&
 zk1(nodiP),GTP(nodi*ndof),tot,Schur(nodiP)
 logical, intent(in) :: pre_cond
 integer, intent(in) :: iproc,nodi,ndof,nodiP,iterM
 double precision, intent(in) :: LoadP_g(nodiP),tolM
 double precision, intent(out) :: Vx(nodi),Vy(nodi),Vel(nodi*ndof)
 double precision, intent(inout) :: Press(nodiP)
 type(dmumps_struc)idV

 if(iproc.eq.0)then
   Press=0.d0
   if(.not.pre_cond)then
     Schur=1.d0
   else
     K_d=1.d0/K_d
     do i=1,nodiP
       do j=RWPTR(i),RWPTR(i+1)-1
         M1(j)=GT(j)*K_d(COLIND(j))
       enddo
     enddo
     Schur=0.d0
     do i=1,nodiP
       do j=RWPTR(i),RWPTR(i+1)-1
         Schur(i)=Schur(i)+M1(j)*GT(j)
       enddo
     enddo
   endif
   GTP=0.d0
   do i=1,nodiP
     do j=RWPTR(i),RWPTR(i+1)-1
       GTP(COLIND(j))=GTP(COLIND(j))+GT(j)*Press(i)
     enddo
   enddo
   idV%RHS=idV%RHS-GTP
 endif
 idV%JOB=6
 call DMUMPS(idV)
 if(iproc.eq.0)then
   Vel=idV%RHS
   do i=1,nodiP
     tot=0.d0
     do j=RWPTR(i),RWPTR(i+1)-1
       tot=tot+GT(j)*Vel(COLIND(j))
     enddo
     rk(i)=tot
   enddo
   rk=rk-LoadP_g
   zk=rk/Schur
   qk=zk
 endif
 if(nproc.gt.1)call mpi_bcast(rk,nodiP,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)

 iu=1
 norm_r0=dsqrt(sum(rk**2)); norm_rk=norm_r0
 open(unit=1,file='conv_uzawa_pcg.dat')
 do while(norm_rk/norm_r0.gt.tolM.and.iu.le.iterM)
   if(iproc.eq.0)then
     pk=0.d0
     do i=1,nodiP
       do j=RWPTR(i),RWPTR(i+1)-1
         pk(COLIND(j))=pk(COLIND(j))+GT(j)*qk(i)
       enddo
     enddo
     idV%RHS=pk
   endif
   if(iu.eq.1)then
     idv%JOB=4
   endif
   idV%JOB=3
   call DMUMPS(idV)
   if(iproc.eq.0)then
     Hk=idV%RHS
     alpha_k=dot_product(rk,zk)/dot_product(pk,Hk)
     Vel=Vel-alpha_k*Hk
     Press=Press+alpha_k*qk
     do i=1,nodiP
       tot=0.d0
       do j=RWPTR(i),RWPTR(i+1)-1
         tot=tot+GT(j)*Hk(COLIND(j))
       enddo
       rk1(i)=tot
     enddo
     rk1=rk-alpha_k*rk1
     zk1=rk1/Schur
     beta_k=dot_product(zk1,rk1)/dot_product(zk,rk)
     qk=zk1+beta_k*qk
     rk=rk1
     zk=zk1
     norm_rk=dsqrt(sum(rk**2))
     write(1,*)iu,norm_rk/norm_r0
   endif
   iu=iu+1
   if(nproc.gt.1)call mpi_bcast(norm_rk,1,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)
 enddo
 if(iproc.eq.0)then
   do i=1,nodi
     Vx(i)=Vel((i*ndof)-1)
     Vy(i)=Vel(i*ndof)
   enddo
 endif
 close(1)

 end subroutine solver_uzawa_pcg

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Elemental_strain(elem_x,elem_y,delta_y,connessioni,elementi,nodi_elem,ngaussP,ndof,nodi,x,y,Vx,Vy,flux_sx,flux_dx,&
 exx,eyy,exy,Vy_elem,div,Press,h0,t0,Viscref,PF,Kc,Temp,q_x,q_y,penalty,element_type,spin_elem)

 implicit none

 integer :: i,j,k,indice,ig
 double precision :: deltaP,L_12,L_21
 logical, intent(in) :: penalty
 integer, intent(in) :: elem_x,elem_y,connessioni(elementi,nodi_elem),elementi,nodi_elem,ngaussP,ndof,nodi,element_type
 double precision, intent(in) :: h0,t0,Viscref,PF,x(nodi),y(nodi),Vx(nodi),Vy(nodi),delta_y(elementi),Kc(elementi),Temp(nodi)
 double precision, intent(out) :: flux_sx(elem_y),flux_dx(elem_y),exx(elementi),eyy(elementi),exy(elementi),Vy_elem(elementi),&
 div(elementi),q_x(elementi),q_y(elementi),spin_elem(elementi)
 double precision, intent(inout) :: Press(elementi)

 do j=1,elem_y
   do i=1,elem_x
     indice=elem_x*(j-1)+i
     if(i.eq.1)then
       flux_sx(j)=((Vx(connessioni(indice,1))+Vx(connessioni(indice,4)))*v0/2.d0)*delta_y(indice)*h0
     endif
     if(i.eq.elem_x)then
       flux_dx(j)=((Vx(connessioni(indice,2))+Vx(connessioni(indice,3)))*v0/2.d0)*delta_y(indice)*h0
     endif
     exx(indice)=0.d0; eyy(indice)=0.d0; exy(indice)=0.d0; L_12=0.d0; L_21=0.d0
     Vy_elem(indice)=0.d0
     q_x(indice)=0.d0; q_y(indice)=0.d0
     ig=1
     call Matrici(ngaussP,ndof,nodi_elem,elementi,nodi,connessioni,x,y,indice,ig,B,D_mu,D_l,dvolu,N,Np,dC,nodi_elemP,Npm,&
          element_type,xg,yg)
     do k=1,nodi_elem
       exx(indice)=exx(indice)+Vx(connessioni(indice,k))*dC(k,1)
       eyy(indice)=eyy(indice)+Vy(connessioni(indice,k))*dC(k,2)
       exy(indice)=exy(indice)+0.5D0*(Vx(connessioni(indice,k))*dC(k,2)+Vy(connessioni(indice,k))*dC(k,1))
       Vy_elem(indice)=Vy_elem(indice)+Vy(connessioni(indice,k))*N(k)
       q_x(indice)=q_x(indice)+Kc(indice)*Temp(connessioni(indice,k))*dC(k,1)
       q_y(indice)=q_y(indice)+Kc(indice)*Temp(connessioni(indice,k))*dC(k,2)
       L_12=L_12+Vx(connessioni(indice,k))*dC(k,2)
       L_21=L_21+Vy(connessioni(indice,k))*dC(k,1)
     enddo
     div(indice)=(exx(indice)+eyy(indice))/t0
     spin_elem(indice)=0.5D0*(L_21-L_12)/t0
     if(penalty)then
       deltaP=-PF*Visc(indice)*div(indice)*Viscref
       Press(indice)=Press(indice)+deltaP
     endif
   enddo
 enddo

end subroutine Elemental_strain

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Smooth_Pressure(elementi,elem_x,elem_y,nodi_elem,nodi_elemP,nodi,np,nodi_P,connessioni,chain,x_chain,y_chain,x,y,&
 delta_x,delta_y,Press,shape,exx,eyy,exy,Plito,Rho,Gy,thick_air,Press_0,element_type,Pnodi)

 Implicit none

 integer :: i,j,k,indice,colonna
 double precision :: ymin,counter(nodi_P),Plito_e(elem_x),P_dx
 integer, intent(in) :: chain,elementi,elem_x,elem_y,nodi_elem,nodi,connessioni(elementi,nodi_elem),element_type,nodi_elemP,np,&
 nodi_P
 double precision, intent(in) :: shape(np),x_chain(chain),y_chain(chain),x(nodi),y(nodi),delta_x(elementi),delta_y(elementi),&
 Rho(elementi),Gy,thick_air,Press_0
 double precision, intent(out) :: Plito(elementi)
 double precision, intent(inout) :: Pnodi(nodi_P),Press(elementi),exx(elementi),eyy(elementi),exy(elementi)

 P_dx=0.d0
 if(element_type.eq.1)then
   counter=0.d0
   do i=1,elementi
     do j=1,np
       Pnodi(connessioni(i,j))=Pnodi(connessioni(i,j))+Press(i)*delta_x(i)*delta_y(i)
       counter(connessioni(i,j))=counter(connessioni(i,j))+delta_x(i)*delta_y(i)
     enddo
   enddo
   Pnodi=Pnodi/counter
   Pnodi(nodi-nodi_x+1:nodi)=Press_0
 endif
 Press=0.d0
 do i=1,elem_x
   do j=elem_y,1,-1
     indice=elem_x*(j-1)+i
     do k=1,np
       Press(indice)=Press(indice)+Pnodi(connessioni(indice,k))*shape(k)
     enddo
     if(.not.free_surface.and.thick_air.ne.0.d0)then
       colonna=INT((x(connessioni(indice,1))/larghezza)*(chain-1))+1
       if(colonna.gt.chain-1)colonna=chain-1
       ymin=(y_chain(colonna+1)-y_chain(colonna))*((x(connessioni(indice,1))-x_chain(colonna))/(x_chain(colonna+1)-&
            x_chain(colonna)))+y_chain(colonna)
       if(y(connessioni(indice,1)).le.ymin.and.y(connessioni(indice,4)).gt.ymin)P_dx=P_dx+(Press(indice)*delta_x(indice))
       if(y(connessioni(indice,1)).gt.ymin)then
         exx(indice)=minval(dabs(exx))
         eyy(indice)=minval(dabs(eyy))
         exy(indice)=minval(dabs(exy))
         Plito(indice)=Press_0+dabs(Rho(indice)*Gy*delta_y(indice))/2.d0
         Plito_e(i)=Press_0+dabs(Rho(indice)*Gy*delta_y(indice))
       elseif(y(connessioni(indice,1)).le.ymin)then
         Plito(indice)=Plito_e(i)+dabs(Rho(indice)*Gy*delta_y(indice))/2.d0
         Plito_e(i)=Plito_e(i)+dabs(Rho(indice)*Gy*delta_y(indice))
       endif
     else
       if(j.eq.elem_y)then
         Plito_e(i)=Press_0+dabs(Rho(indice)*Gy*delta_y(indice))
         Plito(indice)=Press_0+dabs(Rho(indice)*Gy*delta_y(indice))/2.d0
       else
         Plito(indice)=Plito_e(i)+dabs(Rho(indice)*Gy*delta_y(indice))/2.d0
         Plito_e(i)=Plito_e(i)+dabs(Rho(indice)*Gy*delta_y(indice))
       endif
     endif
   enddo
 enddo
 P_dx=P_dx/(larghezza)
 Press=Press-P_dx
 Pnodi=Pnodi-P_dx

 end subroutine Smooth_Pressure

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 Subroutine Nodal_Pressure(nodi_elem,delta_x,delta_y,connessioni,elementi,nodi,P_elem,P_node,Plito,Plito_nodi,n_press,element_type,&
 nodi_P,norm_press_volume,open,phase_changes,P_tot,Press_0,altezza,larghezza,norm_press,elem_x,elem_y,thick_air,Vx,Vy)

 Implicit none

 integer :: i,j,indice
 double precision :: P_norm,counter(nodi_P)
 logical, intent(in) :: open,phase_changes,norm_press_volume,norm_press
 integer, intent(in) :: nodi,nodi_elem,connessioni(elementi,nodi_elem),elementi,n_press,element_type,nodi_P,elem_x,elem_y
 double precision, intent(in) :: delta_x(elementi),delta_y(elementi),Press_0,altezza,larghezza,thick_air,Vx(nodi),Vy(nodi)
 double precision, intent(out) :: Plito_nodi(nodi_P),P_tot(nodi_P)
 double precision, intent(inout) :: P_node(nodi_P),Plito(elementi),P_elem(elementi)

 if(norm_press.and.thick_air.eq.0.d0)then
   if(norm_press_volume)then
     P_norm=(SUM(P_elem*delta_x*delta_y))/(altezza*larghezza)
   else
     P_norm=0.d0
     do i=1,elem_x
       indice=elem_x*(elem_y-1)+i
       P_norm=P_norm+(P_elem(indice)*delta_x(indice))/(larghezza)
     enddo
   endif
   P_elem=P_elem-P_norm
   P_node=P_node-P_norm
 endif
 if(element_type.eq.1)P_node=0.d0
 Plito_nodi=0.d0
 counter=0.d0
 do i=1,elementi
   if(Plito(i).lt.0.d0)Plito(i)=0.d0
   do j=1,n_press
    if(element_type.eq.1)P_node(connessioni(i,j))=P_node(connessioni(i,j))+P_elem(i)*delta_x(i)*delta_y(i)
     Plito_nodi(connessioni(i,j))=Plito_nodi(connessioni(i,j))+Plito(i)*delta_x(i)*delta_y(i)
     counter(connessioni(i,j))=counter(connessioni(i,j))+delta_x(i)*delta_y(i)
   enddo
 enddo
 if(element_type.eq.1)P_node=P_node/counter
 Plito_nodi=Plito_nodi/counter
 Plito_nodi(nodi-nodi_x+1:nodi)=Press_0
 if(open.or.phase_changes)then
   P_tot=P_node
 else
   P_tot=P_node+Plito_nodi
 endif
 do i=1,nodi
   if(.not.norm_press.and.P_tot(i).lt.0.d0)then
     P_tot(i)=0.d0
   endif
 enddo 
 end subroutine Nodal_Pressure

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 Subroutine Nodal_Strain(elementi,nodi,nodi_elem,connessioni,ndime,xmin_elem,delta_x,t0,x,y,Vx,Vy,exx_nodi,eyy_nodi,exy_nodi,&
 L_nodi,element_type)

 Implicit none

 integer :: i,j,counter(nodi)
 double precision :: coord(ndime,nodi_elem),posgp(ndime),dNst(nodi_elem,ndime),jacob(ndime,ndime),detJ,jacob_inv(ndime,ndime),&
 dC(nodi_elem,ndime),dbubble_s,dbubble_t
 integer, intent(in) :: nodi,nodi_elem,ndime,connessioni(elementi,nodi_elem),elementi,element_type
 double precision, intent(in) :: t0,xmin_elem(elementi),delta_x(elementi),x(nodi),y(nodi),Vx(nodi),Vy(nodi)
 double precision, intent(out) :: exx_nodi(nodi),eyy_nodi(nodi),exy_nodi(nodi),L_nodi(nodi,ndime,ndime)

 exx_nodi=0.d0; eyy_nodi=0.d0; exy_nodi=0.d0; L_nodi=0.d0
 counter=0
 do i=1,elementi
   do j=1,nodi_elem
     coord(1,j)=x(connessioni(i,j))
     coord(2,j)=y(connessioni(i,j))
   enddo
   do j=1,nodi_elem
     posgp(1)=(2.d0/delta_x(i))*(x(connessioni(i,j))-xmin_elem(i))-1.d0
     posgp(2)=(4.d0*y(connessioni(i,j))-((1.d0-posgp(1))*y(connessioni(i,1))+(1.d0+posgp(1))*y(connessioni(i,2))+&
              (1.d0+posgp(1))*y(connessioni(i,3))+(1.d0-posgp(1))*y(connessioni(i,4))))/&
              (-(1.d0-posgp(1))*y(connessioni(i,1))-(1.d0+posgp(1))*y(connessioni(i,2))+&
              (1.d0+posgp(1))*y(connessioni(i,3))+(1.d0-posgp(1))*y(connessioni(i,4)))
     if(element_type.eq.1)then
       dNst=RESHAPE((/-0.25D0*(1.d0-posgp(2)),0.25D0*(1.d0-posgp(2)),0.25D0*(1.d0+posgp(2)),&
                      -0.25D0*(1.d0+posgp(2)),-0.25D0*(1.d0-posgp(1)),-0.25D0*(1.d0+posgp(1)),&
                       0.25D0*(1.d0+posgp(1)),0.25D0*(1.d0-posgp(1))/),SHAPE=(/4,2/))
     elseif(element_type.eq.2)then
       dbubble_s=0.25D0*(1.d0-posgp(2)**2)*(1.d0-8.d0*posgp(1)-3.d0*posgp(1)**2-2.d0*posgp(1)*posgp(2))
       dbubble_t=0.25D0*(1.d0-posgp(1)**2)*(1.d0-8.d0*posgp(2)-3.d0*posgp(2)**2-2.d0*posgp(1)*posgp(2))
       dNst=RESHAPE((/-0.25D0*(1.d0-posgp(2))-0.25D0*dbubble_s,0.25D0*(1.d0-posgp(2))-0.25D0*dbubble_s,0.25D0*(1.d0+posgp(2))-&
                      0.25D0*dbubble_s,-0.25D0*(1.d0+posgp(2))-0.25D0*dbubble_s,dbubble_s,-0.25D0*(1.d0-posgp(1))-0.25D0*dbubble_t,&
                      -0.25D0*(1.d0+posgp(1))-0.25D0*dbubble_t,0.25D0*(1.d0+posgp(1))-0.25D0*dbubble_t,0.25D0*(1.d0-posgp(1))-&
                      0.25D0*dbubble_t,dbubble_t/),SHAPE=(/5,2/))  
     endif
     jacob=matmul(coord,dNst)
     detJ=jacob(1,1)*jacob(2,2)-jacob(1,2)*jacob(2,1)
     jacob_inv=RESHAPE((/jacob(2,2)/detJ,-jacob(2,1)/detJ,-jacob(1,2)/detJ,jacob(1,1)/detJ/),SHAPE=(/2,2/))
     dC=matmul(dNst,jacob_inv)
     do k=1,nodi_elem
       exx_nodi(connessioni(i,j))=exx_nodi(connessioni(i,j))+Vx(connessioni(i,k))*dC(k,1)/t0
       eyy_nodi(connessioni(i,j))=eyy_nodi(connessioni(i,j))+Vy(connessioni(i,k))*dC(k,2)/t0
       exy_nodi(connessioni(i,j))=exy_nodi(connessioni(i,j))+0.5D0*(Vx(connessioni(i,k))*dC(k,2)+Vy(connessioni(i,k))*dC(k,1))/t0
       L_nodi(connessioni(i,j),1,1)=L_nodi(connessioni(i,j),1,1)+Vx(connessioni(i,k))*dC(k,1)/t0
       L_nodi(connessioni(i,j),2,1)=L_nodi(connessioni(i,j),2,1)+Vy(connessioni(i,k))*dC(k,1)/t0
       L_nodi(connessioni(i,j),1,2)=L_nodi(connessioni(i,j),1,2)+Vx(connessioni(i,k))*dC(k,2)/t0
       L_nodi(connessioni(i,j),2,2)=L_nodi(connessioni(i,j),2,2)+Vy(connessioni(i,k))*dC(k,2)/t0
     enddo
     counter(connessioni(i,j))=counter(connessioni(i,j))+1
   enddo
 enddo
 exx_nodi=exx_nodi/dble(counter)
 eyy_nodi=eyy_nodi/dble(counter)
 exy_nodi=exy_nodi/dble(counter)
 L_nodi(:,1,1)=L_nodi(:,1,1)/dble(counter)
 L_nodi(:,2,1)=L_nodi(:,2,1)/dble(counter)
 L_nodi(:,1,2)=L_nodi(:,1,2)/dble(counter)
 L_nodi(:,2,2)=L_nodi(:,2,2)/dble(counter)

 end subroutine Nodal_Strain

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine PTe2_marc(elem_marc,n_marc,marcatori,marcatoritot,connessioni,elementi,nodi,delta_x,xmin_elem,x_marc,y_marc,y,&
 nodi_elem,Temp,Ptot,L_nodi,exx_nodi,eyy_nodi,exy_nodi,Tb,Ts,ndof,e2t_ist,Tmarc,Pmarc,Plito,Pmarc_lito,num_mat,type_marc,&
 L_marc,theta_deg,spin)

 Implicit none

 integer :: i,j
 double precision :: posgp(ndof),N(nodi_elem),theta_rad,exxmarc,eyymarc,exymarc
 integer, intent(in) :: marcatori,marcatoritot,elementi,nodi,connessioni(elementi,nodi_elem),elem_marc(marcatoritot),&
 n_marc(marcatori),nodi_elem,ndof,num_mat,type_marc(marcatori)
 
 double precision, intent(in) :: delta_x(elementi),xmin_elem(elementi),x_marc(marcatori),y_marc(marcatori),y(nodi),Temp(nodi),&
 Ptot(nodi),L_nodi(nodi,ndof,ndof),Tb,Ts,Plito(nodi),exx_nodi(nodi),eyy_nodi(nodi),exy_nodi(nodi)

 double precision, intent(out) :: Tmarc(marcatori),Pmarc(marcatori),e2t_ist(marcatori),Pmarc_lito(marcatori),theta_deg(marcatori),&
 L_marc(marcatori,ndof,ndof),spin(marcatori)

 do i=1,marcatori
   posgp(1)=(2.d0/delta_x(elem_marc(n_marc(i))))*(x_marc(i)-xmin_elem(elem_marc(n_marc(i))))-1.d0
   posgp(2)=(4*y_marc(i)-((1.d0-posgp(1))*y(connessioni(elem_marc(n_marc(i)),1))+(1.d0+posgp(1))*y(connessioni(elem_marc&
            (n_marc(i)),2))+(1.d0+posgp(1))*y(connessioni(elem_marc(n_marc(i)),3))+(1.d0-posgp(1))*y(connessioni(elem_marc&
            (n_marc(i)),4))))/(-(1.d0-posgp(1))*y(connessioni(elem_marc(n_marc(i)),1))-(1.d0+posgp(1))*y(connessioni(elem_marc&
            (n_marc(i)),2))+(1.d0+posgp(1))*y(connessioni(elem_marc(n_marc(i)),3))+(1.d0-posgp(1))*y(connessioni(elem_marc&
            (n_marc(i)),4)))
   N=(/0.25D0*(1.d0-posgp(1))*(1.d0-posgp(2)),0.25D0*(1.d0+posgp(1))*(1.d0-posgp(2)),&
       0.25D0*(1.d0+posgp(1))*(1.d0+posgp(2)),0.25D0*(1.d0-posgp(1))*(1.d0+posgp(2))/)
   Tmarc(i)=0.d0; Pmarc(i)=0.d0; Pmarc_lito(i)=0.d0
   L_marc(i,:,:)=0.d0; exxmarc=0.d0; eyymarc=0.d0; exymarc=0.d0
   do j=1,nodi_elem
     Tmarc(i)=Tmarc(i)+Temp(connessioni(elem_marc(n_marc(i)),j))*N(j)
     Pmarc(i)=Pmarc(i)+Ptot(connessioni(elem_marc(n_marc(i)),j))*N(j)
     Pmarc_lito(i)=Pmarc_lito(i)+Plito(connessioni(elem_marc(n_marc(i)),j))*N(j)
     exxmarc=exxmarc+exx_nodi(connessioni(elem_marc(n_marc(i)),j))*N(j)
     eyymarc=eyymarc+eyy_nodi(connessioni(elem_marc(n_marc(i)),j))*N(j)
     exymarc=exymarc+exy_nodi(connessioni(elem_marc(n_marc(i)),j))*N(j)
     L_marc(i,1,1)=L_marc(i,1,1)+L_nodi(connessioni(elem_marc(n_marc(i)),j),1,1)*N(j)
     L_marc(i,1,2)=L_marc(i,1,2)+L_nodi(connessioni(elem_marc(n_marc(i)),j),1,2)*N(j)
     L_marc(i,2,1)=L_marc(i,2,1)+L_nodi(connessioni(elem_marc(n_marc(i)),j),2,1)*N(j)
     L_marc(i,2,2)=L_marc(i,2,2)+L_nodi(connessioni(elem_marc(n_marc(i)),j),2,2)*N(j)
   enddo
   Tmarc(i)=Tmarc(i)*(Tb-Ts)
   e2t_ist(i)=dsqrt(0.5D0*(exxmarc**2+eyymarc**2)+exymarc**2)
   spin(i)=0.5D0*(L_marc(i,2,1)-L_marc(i,1,2))
   theta_rad= 0.5D0*DATAN2(2.D0*exymarc,exxmarc-eyymarc)
   theta_deg(i)=theta_rad*180.D0/ACOS(-1.D0)
 enddo

 end subroutine PTe2_marc

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine water_markers(phase_changes,it,marcatori,num_mat,type_marc,marcatoritot,elem_marc,ph_points_T,ph_points_P,n_marc,&
 elementi,elem_x,W_b,Wmax_b,WX,WXs,minTX,minPX,dTX,dPX,dPXs,W_e,materiale,t_mantle,t_serp,t_wet,C,W_f,Tmarc,Pmarc,H2O_0,H2O_wet,&
 e1,e2t,VV,Pmarc_lito,H2O_serp,H2O_ocean,ic)

 Implicit none

 integer :: i,colonna,riga,rigaS
 double precision :: W_e_tmp(elementi),Wmax_S
 logical, intent(in) :: phase_changes
 integer, intent(in) :: it,marcatori,num_mat,marcatoritot,elem_marc(marcatoritot),ph_points_T,ph_points_P,n_marc(marcatori),&
 elementi,elem_x,t_mantle,t_serp,t_wet,C(elementi),VV(marcatori),ic

 double precision, intent(in) :: WX(ph_points_T,ph_points_P,5),WXs(ph_points_T,ph_points_T),minTX,minPX,dPX,dTX,dPXs,&
 Tmarc(marcatori),Pmarc(marcatori),H2O_0,H2O_wet,e1,e2t(marcatori),Pmarc_lito(marcatori),H2O_serp,H2O_ocean

 character(len=*), intent(in) :: materiale(num_mat)
 double precision, intent(out) :: W_f(marcatori)
 integer, intent(inout) :: type_marc(marcatori)
 double precision, intent(inout) :: Wmax_b(marcatori),W_b(marcatori),W_e(elementi)

 W_e_tmp=W_e
 do i=1,marcatori
   if(phase_changes)then
     colonna=INT(((Tmarc(i)-minTX)/dTX)*ph_points_T)+1
     riga=INT(((Pmarc(i)-minPX)/dPX)*ph_points_P)+1
     if(colonna.gt.ph_points_T)then
       colonna=ph_points_T
     elseif(colonna.lt.1)then
       colonna=1
     endif
     if(riga.gt.ph_points_P)then
       riga=ph_points_P
     elseif(riga.lt.1)then
       riga=1
     endif
     rigaS=INT(((Pmarc(i)-minPX)/dPXs)*ph_points_T)+1
     if(rigaS.gt.ph_points_T)then
       rigaS=ph_points_T
     elseif(rigaS.lt.1)then
       rigaS=1
     endif
     Wmax_S=min(WXs(colonna,rigaS),H2O_serp)
   else
     Wmax_S=H2O_serp
   endif
   if(materiale(type_marc(i)).eq.'upper oceanic crust'.or.materiale(type_marc(i)).eq.'lower oceanic crust')then
     if(phase_changes)then
       Wmax_b(i)=min(WX(colonna,riga,4),H2O_ocean)
     else
       Wmax_b(i)=H2O_ocean
     endif
     if(it.eq.1.and.W_b(i).eq.0.d0)W_b(i)=Wmax_b(i)
   elseif(materiale(type_marc(i)).eq.'lithospheric mantle'.or.materiale(type_marc(i)).eq.'asthenospheric mantle')then
     if(it.eq.1.and.W_b(i).eq.0.d0)W_b(i)=H2O_0
     Wmax_b(i)=H2O_wet
   elseif(materiale(type_marc(i)).eq.'wet mantle')then
     if(it.eq.1.and.W_b(i).eq.0.d0)W_b(i)=H2O_wet
     Wmax_b(i)=H2O_wet
   elseif(materiale(type_marc(i)).eq.'serpentine')then
     W_b(i)=Wmax_S
     Wmax_b(i)=Wmax_S
   else
     Wmax_b(i)=0.d0
   endif

   W_f(i)=W_e_tmp(elem_marc(n_marc(i)))/C(elem_marc(n_marc(i)))
   if(.not.equilib)then
     if(phase_changes)then
       if(Wmax_S.gt.H2O_wet.and.(W_b(i)+W_f(i)).gt.H2O_wet.and.(materiale(type_marc(i)).eq.'lithospheric mantle'.or.&
          materiale(type_marc(i)).eq.'asthenospheric mantle'.or.materiale(type_marc(i)).eq.'wet mantle'))then
         Wmax_b(i)=Wmax_S
         type_marc(i)=t_serp
       endif
       if((Wmax_S.le.H2O_wet.or.(W_b(i)+W_f(i)).le.H2O_wet).and.materiale(type_marc(i)).eq.'serpentine')then
         Wmax_b(i)=H2O_wet
         type_marc(i)=t_mantle
       endif
     else
       if((W_b(i)+W_f(i)).gt.H2O_wet.and.Tmarc(i).le.(751.d0+(0.18D0*Pmarc(i)/1.d06)-(3.1D-05*(Pmarc(i)/1.d06)**2)).and.&
          (materiale(type_marc(i)).eq.'lithospheric mantle'.or.materiale(type_marc(i)).eq.'asthenospheric mantle'.or.&
          materiale(type_marc(i)).eq.'wet mantle'))then
         Wmax_b(i)=Wmax_S
         type_marc(i)=t_serp
       endif 
       if(type_marc(i).eq.t_wet.or.type_marc(i).eq.t_mantle)then
         if(Pmarc(i).lt.2.5D09.and.Pmarc(i).ge.(0.042D09*Tmarc(i)-40.54D09).and.(W_b(i)+W_f(i)).gt.H2O_0)then
           Wmax_b(i)=H2O_wet/2.d0
           type_marc(i)=t_wet
         elseif(Pmarc(i).lt.2.5D09.and.Pmarc(i).lt.(0.042D09*Tmarc(i)-40.54D09).and.(W_b(i)+W_f(i)).gt.H2O_0)then
           Wmax_b(i)=H2O_wet/4.d0
           type_marc(i)=t_wet
         elseif(Pmarc(i).ge.2.5D09.and.Pmarc(i).lt.(-0.023D09*Tmarc(i)+25.98D09).and.(W_b(i)+W_f(i)).gt.H2O_0)then
           Wmax_b(i)=H2O_wet
           type_marc(i)=t_wet
         else
           Wmax_b(i)=H2O_0
           type_marc(i)=t_mantle
         endif
       endif
     endif
     if(.not.phase_changes.and.(materiale(type_marc(i)).eq.'upper oceanic crust'.or.materiale(type_marc(i)).eq.&
        'lower oceanic crust'))then
       if(Pmarc(i).lt.2.4D09.and.Pmarc(i).ge.(0.012D09*Tmarc(i)-7.2D09))then
         Wmax_b(i)=H2O_ocean
       elseif(Pmarc(i).lt.2.4D09.and.Pmarc(i).lt.(0.012D09*Tmarc(i)-7.2D09).and.Pmarc(i).ge.(0.024D09*Tmarc(i)-18.55D09))then
         Wmax_b(i)=2.d0
       elseif(Pmarc(i).lt.2.4D09.and.Pmarc(i).lt.(0.024D09*Tmarc(i)-18.55D09))then
         Wmax_b(i)=1.5D0
       elseif(Pmarc(i).ge.2.4D09.and.Pmarc(i).ge.(0.008D09*Tmarc(i)-4.d09).and.Tmarc(i).lt.923.15D0.and.Pmarc(i).lt.7.d09)then
         Wmax_b(i)=1.d0
       elseif(Pmarc(i).ge.7.d09)then
         Wmax_b(i)=0.1D0
       else
         Wmax_b(i)=0.5D0
       endif
     endif
   endif
   if(ic.eq.1)W_b(i)=W_b(i)
   if(W_b(i).gt.Wmax_b(i))then
     W_e_tmp(elem_marc(n_marc(i)))=W_e_tmp(elem_marc(n_marc(i)))+(W_b(i)-Wmax_b(i))
     W_b(i)=Wmax_b(i)
   endif
 enddo
 W_e=0.d0
 do i=1,marcatori
   W_f(i)=W_e_tmp(elem_marc(n_marc(i)))/C(elem_marc(n_marc(i)))
   if(W_f(i).gt.0.d0.and.W_b(i).lt.Wmax_b(i))then
     if(W_f(i).gt.(Wmax_b(i)-W_b(i)))then
       W_f(i)=W_f(i)-(Wmax_b(i)-W_b(i))
       W_b(i)=Wmax_b(i)
     else
       W_b(i)=W_b(i)+W_f(i)
       W_f(i)=0.d0
     endif
   endif
   W_e(elem_marc(n_marc(i)))=W_e(elem_marc(n_marc(i)))+W_f(i)
 enddo
 do i=elementi,elem_x+1,-1
   W_e_tmp(i)=W_e(i-elem_x)
 enddo
 W_e=0.d0
 do i=1,marcatori
   W_f(i)=W_e_tmp(elem_marc(n_marc(i)))/C(elem_marc(n_marc(i)))
   if(W_f(i).gt.0.d0.and.W_b(i).lt.Wmax_b(i))then
     if(W_f(i).gt.(Wmax_b(i)-W_b(i)))then
       W_f(i)=W_f(i)-(Wmax_b(i)-W_b(i))
       W_b(i)=Wmax_b(i)
     else
       W_b(i)=W_b(i)+W_f(i)
       W_f(i)=0.d0
     endif
   endif
   W_e(elem_marc(n_marc(i)))=W_e(elem_marc(n_marc(i)))+W_f(i)
 enddo

 end subroutine water_markers

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine melt(materiale,W_b,W_f,W_e,melt_fraction,Pmarc,Tmarc,Rho_melt,Rho_M,alpha_M,Cp_M,Tref_M,num_mat,Cp_melt,alpha_melt,&
 W_m,Wmax_b,kappa,gamma,melting,chi,lambda,DH2O,A1,A2,A3,x_t,y_t,tol,Hl,t_oc,t_mantleM,t_lmantle,type_marc,melt_oc,ocean,melt_ext,&
 p_oc)

 Implicit none

 integer :: it
 double precision :: water,press,T_sol,T_sl,temp,x0,x1,f0,f1,xc,fc,P_sol,deltaT,deltaT_max,melt_max,dT,dP
 double precision, external :: molten,delta,roots
 logical, intent(in) :: melting,ocean
 character(len=*), intent(in) :: materiale
 integer, intent(in) :: num_mat,t_oc,t_mantleM,t_lmantle
 double precision, intent(in) :: Pmarc,Tmarc,Rho_M(num_mat),alpha_M(num_mat),Tref_M(num_mat),Cp_M(num_mat),kappa,gamma,chi,&
 lambda,DH2O,A1,A2,A3,x_t,y_t,tol,Hl,melt_ext

 logical, intent(inout) :: melt_oc
 integer, intent(inout) :: type_marc
 double precision, intent(inout) :: W_b,W_f,W_e,W_m,melt_fraction,Rho_melt,Cp_melt,alpha_melt,Wmax_b,p_oc

 if(melting)then
   W_m=0.d0
   water=W_b+W_f+W_m
   if(Pmarc.lt.1.D10)then
     press=Pmarc/1.d09
     temp=Tmarc-273.15D0
     T_sol=A1+(A2*press)+(A3*(press**2))
     T_sl=x_t*log(press)+y_t
     x0=0.d0
     f0=molten(temp,T_sol,T_sl,kappa,water,DH2O,gamma,x0)
     x1=1.d0
     f1=molten(temp,T_sol,T_sl,kappa,water,DH2O,gamma,x1)
     if(f0*f1.le.0.d0.and.(materiale.eq.'lithospheric mantle'.or.materiale.eq.'melt'.or.materiale.eq.'asthenospheric mantle'.or.&
        materiale.eq.'wet mantle'))then
       it=1
       fc=f0
       do while(dabs(fc).gt.tol.and.it.le.100)
         xc=x1-f1*((x1-x0)/(f1-f0))
         fc=molten(temp,T_sol,T_sl,kappa,water,DH2O,gamma,xc)
         if(f0*fc.le.0.d0)then
           x1=xc
         else
           x0=xc
         endif
         f0=molten(temp,T_sol,T_sl,kappa,water,DH2O,gamma,x0)
         f1=molten(temp,T_sol,T_sl,kappa,water,DH2O,gamma,x1)
         it=it+1
       enddo
       deltaT_max=kappa*(chi*(press**lambda)+press)**gamma
       melt_max=(temp-(T_sol-deltaT_max))/T_sl
       melt_fraction=min(xc,melt_max)
       if(melt_fraction.lt.0.d0)melt_fraction=0.d0
       if(melt_fraction.gt.1.d0)melt_fraction=1.d0
       deltaT=min(kappa*(water/(DH2O*(1.d0-melt_fraction)+melt_fraction))**gamma,deltaT_max)
       dT=dabs(temp-(T_sol-deltaT))
       if(delta(A3,A2,A1-temp-deltaT).gt.0.d0)then
         P_sol=min(roots(A3,A2,dsqrt(delta(A3,A2,A1-temp-deltaT))),roots(A3,A2,-dsqrt(delta(A3,A2,A1-temp-deltaT))))*1.d09
       elseif(delta(A3,A2,A1-temp-deltaT).eq.0.d0)then
         P_sol=roots(A3,A2,0.d0)*1.d09
       endif
       dP=(Tmarc*dabs(Pmarc-P_sol))
       if(dT.lt.1.d0.or.dP.lt.1.d0)melt_fraction=0.d0
       if(melt_fraction.gt.0.d0)then
         if(melt_fraction.gt.melt_ext/100.d0)then
           melt_fraction=melt_ext/100.d0
           if(ocean)then
             melt_oc=.true.
             if(Pmarc.lt.p_oc)p_oc=Pmarc
           endif
         endif
         type_marc=t_mantleM
         Rho_melt=Rho_M(type_marc)*(1.d0-alpha_M(type_marc)*(Tmarc-Tref_M(type_marc)))
         Cp_melt=Cp_M(type_marc)+((Hl*melt_fraction)/dT)
         alpha_melt=alpha_M(type_marc)+((Rho_melt*Hl*melt_fraction)/dP)
       elseif(melt_fraction.le.0.d0.and.type_marc.eq.t_mantleM)then
         type_marc=t_lmantle
       endif
     elseif(f0*f1.gt.0.d0.and.type_marc.eq.t_mantleM)then
       melt_fraction=0.d0
       type_marc=t_lmantle
     endif
   endif
   W_m=(water*melt_fraction)/(DH2O+(melt_fraction*(1.d0-DH2O)))
   Wmax_b=Wmax_b*(1.d0-melt_fraction)
   W_b=min(water-W_m,Wmax_b)
   W_f=water-W_m-W_b
   W_e=W_e+W_f
 else
   Rho_melt=Rho_M(t_mantle)
   Cp_melt=Cp_M(t_mantle)
   alpha_melt=alpha_M(t_mantle)
 endif
    
 end subroutine melt

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine marker_ph_changes_properties(Rho_marc,Cp_marc,alpha_marc,Tmarc,Pmarc,materiale,maxTph_m,maxPph_m,minTph_m,minPph_m,&
 rho_ph_M,cp_ph_M,alpha_ph_M,maxTph_UC,maxPph_UC,minTph_UC,minPph_UC,rho_ph_UC,cp_ph_UC,alpha_ph_UC,maxTph_LC,maxPph_LC,&
 minTph_LC,minPph_LC,rho_ph_LC,cp_ph_LC,alpha_ph_LC,maxTph_O,maxPph_O,minTph_O,minPph_O,rho_ph_O,cp_ph_O,alpha_ph_O,maxTph_S,&
 maxPph_S,minTph_S,minPph_S,rho_ph_S,cp_ph_S,alpha_ph_S,maxTph_Sp,maxPph_Sp,minTph_Sp,minPph_Sp,rho_ph_SP,cp_ph_Sp,alpha_ph_Sp,&
 Rho_marcC,ph_points_M_T,ph_points_M_P,ph_points_UC_T,ph_points_UC_P,ph_points_LC_T,ph_points_LC_P,ph_points_O_T,ph_points_O_P,&
 ph_points_S_T,ph_points_S_P,ph_points_Sp_T,ph_points_Sp_P,Cpref,alpharef)

 Implicit none

 integer :: riga,colonna
 integer, intent(in) :: ph_points_M_T,ph_points_M_P,ph_points_UC_T,ph_points_UC_P,ph_points_LC_T,ph_points_LC_P,ph_points_O_T,&
 ph_points_O_P,ph_points_S_T,ph_points_S_P,ph_points_Sp_T,ph_points_Sp_P
 double precision, intent(in) :: Cpref,alpharef,Pmarc,Tmarc,maxTph_m,maxPph_m,minTph_m,minPph_m,rho_ph_M(ph_points_M_T,&
 ph_points_M_P),cp_ph_M(ph_points_M_T,ph_points_M_P),alpha_ph_M(ph_points_M_T,ph_points_M_P),maxTph_UC,maxPph_UC,minTph_UC,&
 minPph_UC,rho_ph_UC(ph_points_UC_T,ph_points_UC_P),cp_ph_UC(ph_points_UC_T,ph_points_UC_P),alpha_ph_UC(ph_points_UC_T,&
 ph_points_UC_P),maxTph_LC,maxPph_LC,minTph_LC,minPph_LC,rho_ph_LC(ph_points_LC_T,ph_points_LC_P),cp_ph_LC(ph_points_LC_T,&
 ph_points_LC_P),alpha_ph_LC(ph_points_LC_T,ph_points_LC_P),maxTph_O,maxPph_O,minTph_O,minPph_O,rho_ph_O(ph_points_O_T,&
 ph_points_O_P),cp_ph_O(ph_points_O_T,ph_points_O_P),alpha_ph_O(ph_points_O_T,ph_points_O_P),maxTph_S,maxPph_S,minTph_S,minPph_S,&
 rho_ph_S(ph_points_S_T,ph_points_S_P),cp_ph_S(ph_points_S_T,ph_points_S_P),alpha_ph_S(ph_points_S_T,ph_points_S_P),maxTph_Sp,&
 maxPph_Sp,minTph_Sp,minPph_Sp,rho_ph_SP(ph_points_Sp_T,ph_points_Sp_P),cp_ph_Sp(ph_points_Sp_T,ph_points_Sp_P),&
 alpha_ph_Sp(ph_points_Sp_T,ph_points_Sp_P)
 
 character(len=*), intent(in) :: materiale
 double precision, intent(out) :: Cp_marc,alpha_marc,Rho_marc,Rho_marcC

 if(materiale.eq.'air')then
   Rho_marc=1.d0
   alpha_marc=alpharef
   Cp_marc=Cpref
 elseif(materiale.eq.'lithospheric mantle'.or.materiale.eq.'wet mantle'.or.materiale.eq.'asthenospheric mantle'.or.materiale.eq.&
        'melt')then
   colonna=INT(((Tmarc-minTph_M)/(maxTph_M-minTph_M))*ph_points_M_T)+1
   riga=INT(((Pmarc-minPph_M)/(maxPph_M-minPph_M))*ph_points_M_P)+1
   if(colonna.gt.ph_points_M_T)then
     colonna=ph_points_M_T
   elseif(colonna.lt.1)then
     colonna=1
   endif
   if(riga.gt.ph_points_M_P)then
     riga=ph_points_M_P
   elseif(riga.lt.1)then
     riga=1
   endif
   Rho_marc=rho_ph_M(colonna,riga)
   alpha_marc=alpha_ph_M(colonna,riga)
   Cp_marc=cp_ph_M(colonna,riga)
 elseif(materiale.eq.'upper continental crust')then
   colonna=INT(((Tmarc-minTph_UC)/(maxTph_UC-minTph_UC))*ph_points_UC_T)+1
   riga=INT(((Pmarc-minPph_UC)/(maxPph_UC-minPph_UC))*ph_points_UC_P)+1
   if(colonna.gt.ph_points_UC_T)then
     colonna=ph_points_UC_T
   elseif(colonna.lt.1)then
     colonna=1
   endif
   if(riga.gt.ph_points_UC_P)then
     riga=ph_points_UC_P
   elseif(riga.lt.1)then
     riga=1
   endif
   Rho_marc=rho_ph_UC(colonna,riga)
   alpha_marc=alpha_ph_UC(colonna,riga)
   Cp_marc=cp_ph_UC(colonna,riga)
 elseif(materiale.eq.'lower continental crust')then
   colonna=INT(((Tmarc-minTph_LC)/(maxTph_LC-minTph_LC))*ph_points_LC_T)+1
   riga=INT(((Pmarc-minPph_LC)/(maxPph_LC-minPph_LC))*ph_points_LC_P)+1
   if(colonna.gt.ph_points_LC_T)then
     colonna=ph_points_LC_T
   elseif(colonna.lt.1)then
     colonna=1
   endif
   if(riga.gt.ph_points_LC_P)then
     riga=ph_points_LC_P
   elseif(riga.lt.1)then
     riga=1
   endif
   Rho_marc=rho_ph_LC(colonna,riga)
   alpha_marc=alpha_ph_LC(colonna,riga)
   Cp_marc=cp_ph_LC(colonna,riga)
 elseif(materiale.eq.'upper oceanic crust'.or.materiale.eq.'lower oceanic crust')then
   colonna=INT(((Tmarc-minTph_O)/(maxTph_O-minTph_O))*ph_points_O_T)+1
   riga=INT(((Pmarc-minPph_O)/(maxPph_O-minPph_O))*ph_points_O_P)+1
   if(colonna.gt.ph_points_O_T)then
     colonna=ph_points_O_T
   elseif(colonna.lt.1)then
     colonna=1
   endif
   if(riga.gt.ph_points_O_P)then
     riga=ph_points_O_P
   elseif(riga.lt.1)then
     riga=1
   endif
   Rho_marc=rho_ph_O(colonna,riga)
   alpha_marc=alpha_ph_O(colonna,riga)
   Cp_marc=cp_ph_O(colonna,riga)
 elseif(materiale.eq.'sediment')then
   colonna=INT(((Tmarc-minTph_S)/(maxTph_S-minTph_S))*ph_points_S_T)+1
   riga=INT(((Pmarc-minPph_S)/(maxPph_S-minPph_S))*ph_points_S_P)+1
   if(colonna.gt.ph_points_S_T)then
     colonna=ph_points_S_T
   elseif(colonna.lt.1)then
     colonna=1
   endif
   if(riga.gt.ph_points_S_P)then
     riga=ph_points_S_P
   elseif(riga.lt.1)then
     riga=1
   endif
   Rho_marc=rho_ph_S(colonna,riga)
   alpha_marc=alpha_ph_S(colonna,riga)
   Cp_marc=cp_ph_S(colonna,riga)
 elseif(materiale.eq.'serpentine')then
   colonna=INT(((Tmarc-minTph_Sp)/(maxTph_Sp-minTph_Sp))*ph_points_Sp_T)+1
   riga=INT(((Pmarc-minPph_Sp)/(maxPph_Sp-minPph_Sp))*ph_points_Sp_P)+1
   if(colonna.gt.ph_points_Sp_T)then
     colonna=ph_points_Sp_T
   elseif(colonna.lt.1)then
     colonna=1
   endif
   if(riga.gt.ph_points_Sp_P)then
     riga=ph_points_Sp_P
   elseif(riga.lt.1)then
     riga=1
   endif
   Rho_marc=rho_ph_Sp(colonna,riga)
   alpha_marc=alpha_ph_Sp(colonna,riga)
   Cp_marc=cp_ph_Sp(colonna,riga)
 endif
 Rho_marcC=Rho_marc

 end subroutine marker_ph_changes_properties

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Marker_properties(Rho_marc,Cp_marc,alpha_marc,Tmarc,Pmarc,materiale,Rho_marcC,Rho_M,Cp_M,alpha_M,Tref_M,Rho_S,water,&
 delta_water)

 Implicit none

 double precision, intent(in) :: Pmarc,Tmarc,Rho_M,Cp_M,alpha_M,Tref_M,Rho_S,water,delta_water
 character(len=*), intent(in) :: materiale
 double precision, intent(out) :: Cp_marc,alpha_marc,Rho_marc,Rho_marcC

 if(materiale.eq.'melt')then
   Rho_marc=Rho_S*(1.d0-alpha_M*(Tmarc-Tref_M))
   Rho_marcC=Rho_S
 else
   Rho_marc=Rho_M*(1.d0-alpha_M*(Tmarc-Tref_M)-water*delta_water)
   Rho_marcC=Rho_M
 endif
 alpha_marc=alpha_M
 Cp_marc=Cp_M

 end subroutine Marker_properties

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Linear_visc(media,marcatori,elementi,n_marc,marcatoritot,elem_marc,type_marc,C,melt_fraction,Viscref,Visc,Visc_vp,&
 type_elem,num_mat)

 Implicit none

 integer :: i,cont(elementi,num_mat)
 character(len=*), intent(in) :: media
 integer, intent(in) :: marcatori,elementi,num_mat,n_marc(marcatori),marcatoritot,elem_marc(marcatoritot),type_marc(marcatori),&
 C(elementi)
 double precision, intent(in) :: melt_fraction(marcatori),Viscref
 integer, intent(out) :: type_elem(elementi)
 double precision, intent(out) :: Visc(elementi),Visc_vp(marcatori)

 if(media.eq.'aritmetica'.or.media.eq.'armonica')then
   Visc=0.d0
 else
   Visc=1.d0
 endif
 cont=0.d0
 do i=1,marcatori
   if(media.eq.'aritmetica')then
     Visc(elem_marc(n_marc(i)))=Visc(elem_marc(n_marc(i)))+(((1.d0-melt_fraction(i))*Visc_M(type_marc(i))*&
                                dexp(-10.d0*melt_fraction(i)))/dble(C(elem_marc(n_marc(i)))))
   elseif(media.eq.'armonica')then
     Visc(elem_marc(n_marc(i)))=Visc(elem_marc(n_marc(i)))+(1.d0/((1.d0-melt_fraction(i))*Visc_M(type_marc(i))*&
                                dexp(-10.d0*melt_fraction(i))))
   else
     Visc(elem_marc(n_marc(i)))=Visc(elem_marc(n_marc(i)))*(((1.d0-melt_fraction(i))*Visc_M(type_marc(i))*&
                                dexp(-10.d0*melt_fraction(i)))**(1.d0/dble(C(elem_marc(n_marc(i))))))
   endif
   Visc_vp(i)=Visc_M(type_marc(i))/Viscref
   cont(elem_marc(n_marc(i)),type_marc(i))=cont(elem_marc(n_marc(i)),type_marc(i))+1
 enddo
 if(media.eq.'armonica')Visc=dble(C)/Visc
 Visc=Visc/Viscref
 do i=1,elementi
   type_elem(i)=maxloc(cont(i,:),DIM=1)
 enddo

 end subroutine Linear_visc

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Viscosita(coeffA,ndisl,Va,Ea,Cohe_0,coeffAdf,Eadf,Vadf,teta_fr_0,num_mat,materiale,Rgas,elem_marc,pi,Visc_M,grain_m,&
 grain_p,Visc_max,Visc_min,C,elementi,media,Viscref,Visc,marcatori,marcatoritot,Pmarc,Tmarc,Visc_eff,n_marc,type_marc,e2t_p,e2t_v,&
 e2t_ist,VV,W_b,melt_fraction,teta_fr_inf,Cohe_inf,Ws,e0,e1,e0v,e1v,alpham_dl,alpham_df,rw,OH_0,Pmarc_lito,diffusion,rheology,&
 eff_average,f_scale,uniaxial,teta_elem,cohe_elem,idratazione,peierls,Ea_pe,ndisl_pe,Va_pe,coeffA_pe,type_elem,def_elem)

 Implicit none

 integer :: i,VVm,cont(elementi,num_mat),cont_def(elementi,5)
 double precision :: yield,Visc_pl,Visc_dl,Visc_df,Visc_pe,teta_fr,Cohe,Wv,Visc_cp,Visc_vp,ev,ep
 logical, intent(in) :: diffusion(num_mat),eff_average,uniaxial(num_mat),idratazione,peierls(num_mat)
 integer, intent(in) :: elementi,num_mat,marcatori,n_marc(marcatori),marcatoritot,elem_marc(marcatoritot),C(elementi),&
 rheology(num_mat),type_marc(marcatori)

 double precision, intent(in) :: coeffA(num_mat),ndisl(num_mat),Va(num_mat),Ea(num_mat),Cohe_0(num_mat),coeffAdf(num_mat),&
 Eadf(num_mat),Vadf(num_mat),teta_fr_0(num_mat),Visc_M(num_mat),Rgas,pi,Visc_max(num_mat),Visc_min(num_mat),Viscref,&
 W_b(marcatori),Tmarc(marcatori),Pmarc(marcatori),e2t_ist(marcatori),melt_fraction(marcatori),e0,e1,e0v,e1v,alpham_dl,alpham_df,rw,&
 OH_0,teta_fr_inf(num_mat),Cohe_inf(num_mat),Ws(num_mat),f_scale(num_mat),Pmarc_lito(marcatori),Ea_pe(num_mat),ndisl_pe(num_mat),&
 Va_pe(num_mat),coeffA_pe(num_mat),grain_m(num_mat),grain_p(num_mat)

 character(len=*), intent(in) :: media,materiale(num_mat)
 integer, intent(out) :: VV(marcatori),type_elem(elementi),def_elem(elementi)
 double precision, intent(out) :: Visc(elementi),Visc_eff(marcatori),teta_elem(elementi),cohe_elem(elementi)
 double precision, intent(inout) :: e2t_p(marcatori),e2t_v(marcatori)

 teta_elem=0.d0; Cohe_elem=0.d0
 cont=0; cont_def=0
 if(media.eq.'aritmetica'.or.media.eq.'armonica')then
   Visc=0.d0
 else
   Visc=1.d0
 endif
 do i=1,marcatori
   if(materiale(type_marc(i)).eq.'air')then
     e2t_p(i)=0.d0
     e2t_v(i)=0.d0
   endif
   Wv=1.d0; teta_fr=teta_fr_0(type_marc(i)); Cohe=Cohe_0(type_marc(i))
   if(e2t_v(i).ge.e0v)Wv=1.d0+(Ws(type_marc(i))-1.d0)*((e2t_v(i)-e0v)/(e1v-e0v))
   if(e2t_p(i).ge.e0)then
     teta_fr=teta_fr_0(type_marc(i))+(teta_fr_inf(type_marc(i))-teta_fr_0(type_marc(i)))*((e2t_p(i)-e0)/(e1-e0))
     Cohe=Cohe_0(type_marc(i))+(Cohe_inf(type_marc(i))-Cohe_0(type_marc(i)))*((e2t_p(i)-e0)/(e1-e0))
   endif
   Visc_dl=0.5D0*f_scale(type_marc(i))*(1.d0/(Wv*(coeffA(type_marc(i))**(1.d0/ndisl(type_marc(i))))))*&
           (e2t_ist(i)**((1.d0-ndisl(type_marc(i)))/(1.d0*ndisl(type_marc(i)))))*dexp((Ea(type_marc(i))+&
           Va(type_marc(i))*Pmarc(i))/(ndisl(type_marc(i))*Rgas*Tmarc(i)))*dexp(alpham_dl*melt_fraction(i))
   Visc_df=0.5D0*((grain_m(type_marc(i))**grain_p(type_marc(i)))/(Wv*coeffAdf(type_marc(i))))*dexp((Eadf(type_marc(i))+&
           Vadf(type_marc(i))*Pmarc(i))/(Rgas*Tmarc(i)))*dexp(alpham_df*melt_fraction(i))
   Visc_pe=0.5D0*(1.d0/(Wv*(coeffA_pe(type_marc(i))**(1.d0/ndisl_pe(type_marc(i))))))*&
           (e2t_ist(i)**((1.d0-ndisl_pe(type_marc(i)))/(1.d0*ndisl_pe(type_marc(i)))))*dexp((Ea_pe(type_marc(i))+&
           Va_pe(type_marc(i))*Pmarc(i))/(ndisl_pe(type_marc(i))*Rgas*Tmarc(i)))
   if(uniaxial(type_marc(i)))then
     Visc_dl=Visc_dl*(2.d0**((1.d0-ndisl(type_marc(i)))/ndisl(type_marc(i))))/(3.d0**((ndisl(type_marc(i))+1.d0)/&
             (2.d0*ndisl(type_marc(i)))))
     Visc_df=Visc_df/3.d0
   endif
   if(idratazione.and.(materiale(type_marc(i)).eq.'lithospheric mantle'.or.materiale(type_marc(i)).eq.'asthenospheric mantle'.or.&
      materiale(type_marc(i)).eq.'wet mantle').and.W_b(i).gt.OH_0)then
     Visc_dl=Visc_dl*(W_b(i)/OH_0)**(-rw)
     Visc_df=Visc_df*(W_b(i)/OH_0)**(-rw)
     Visc_pe=Visc_pe*(W_b(i)/OH_0)**(-rw)
   endif
   yield=Cohe*DCOS(teta_fr*pi/180.d0)+Pmarc(i)*DSIN(teta_fr*pi/180.d0)
   Visc_pl=yield/(2.d0*e2t_ist(i))
   if(diffusion(type_marc(i)).and..not.peierls(type_marc(i)))then
     Visc_cp=((1.d0/Visc_dl)+(1.d0/Visc_df))**(-1)
     if(min(Visc_dl,Visc_df).eq.Visc_df)then
       VVm=3
     else
       VVm=2
     endif
   elseif(.not.diffusion(type_marc(i)).and.peierls(type_marc(i)))then
     Visc_cp=((1.d0/Visc_dl)+(1.d0/Visc_pe))**(-1)
     if(min(Visc_dl,Visc_pe).eq.Visc_pe)then
       VVm=4
     else
       VVm=2
     endif
   elseif(diffusion(type_marc(i)).and.peierls(type_marc(i)))then
     Visc_cp=((1.d0/Visc_dl)+(1.d0/Visc_df)+(1.d0/Visc_pe))**(-1)
     if(min(Visc_dl,Visc_df,Visc_pe).eq.Visc_df)then
       VVm=3
     elseif(min(Visc_dl,Visc_df,Visc_pe).eq.Visc_dl)then
       VVm=2
     else
       VVm=4
     endif
   else
     Visc_cp=Visc_dl
     VVm=2
   endif
   if(rheology(type_marc(i)).eq.1)then
     Visc_vp=Visc_M(type_marc(i))
     VV(i)=1
   elseif(rheology(type_marc(i)).eq.2)then
     Visc_vp=Visc_cp
     VV(i)=VVm
   elseif((rheology(type_marc(i)).eq.3))then
     Visc_vp=Visc_pl
     VV(i)=5
   elseif(rheology(type_marc(i)).eq.4)then
     if(eff_average)then
       Visc_vp=((1.d0/Visc_cp)+(1.d0/Visc_pl))**(-1)
     else
       Visc_vp=min(Visc_pl,Visc_cp)
     endif
     if(Visc_pl.lt.Visc_cp)then
       VV(i)=5
     else
       VV(i)=VVm
     endif
   endif
   if(eff_average)then
     Visc_eff(i)=(Visc_min(type_marc(i))+((1.d0/Visc_max(type_marc(i)))+(1.d0/Visc_vp))**(-1))/Viscref
   else
     Visc_eff(i)=min(max(Visc_vp,Visc_min(type_marc(i))),Visc_max(type_marc(i)))/Viscref
   endif
   if(media.eq.'aritmetica')then
     Visc(elem_marc(n_marc(i)))=Visc(elem_marc(n_marc(i)))+(Visc_eff(i)/dble(C(elem_marc(n_marc(i)))))
   elseif(media.eq.'armonica')then
     Visc(elem_marc(n_marc(i)))=Visc(elem_marc(n_marc(i)))+(1.d0/Visc_eff(i))
   else
     Visc(elem_marc(n_marc(i)))=Visc(elem_marc(n_marc(i)))*(Visc_eff(i)**(1.d0/dble(C(elem_marc(n_marc(i))))))
   endif
   teta_elem(elem_marc(n_marc(i)))=teta_elem(elem_marc(n_marc(i)))+(teta_fr/dble(C(elem_marc(n_marc(i)))))
   cohe_elem(elem_marc(n_marc(i)))=cohe_elem(elem_marc(n_marc(i)))+(Cohe/dble(C(elem_marc(n_marc(i)))))
   cont(elem_marc(n_marc(i)),type_marc(i))=cont(elem_marc(n_marc(i)),type_marc(i))+1
   cont_def(elem_marc(n_marc(i)),VV(i))=cont_def(elem_marc(n_marc(i)),VV(i))+1
 enddo
 if(media.eq.'armonica')Visc=dble(C)/Visc
 do i=1,elementi
   type_elem(i)=maxloc(cont(i,:),DIM=1)
   def_elem(i)=maxloc(cont_def(i,:),DIM=1)
 enddo

 end subroutine Viscosita

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine serpentinization(pm,tm,type_marc,em,ex,VV,elementi,t_serp)
 
 Implicit none
 
 integer :: i,type_old
 double precision :: ps
 integer, intent(in) :: em,ex,VV(elementi),elementi,t_serp
 double precision, intent(in) :: pm,tm
 integer, intent(inout) :: type_marc

 type_old=type_marc
 if(pm.ge.2.d09)then
   ps=-4.2D09*((tm-853.15D0)/145.d0)+6.2D09
   if(pm.lt.ps)type_marc=t_serp
 else
   ps=-1.8D09*((tm-998.15D0)/(-225.d0))+2.d09
   if(pm.gt.ps)type_marc=t_serp
 endif
 if(type_marc.eq.t_serp)then
   i=em+ex
   do while(i.lt.elementi)
     if(VV(i).ne.5)type_marc=type_old
     i=i+ex
   enddo
 endif

 end subroutine serpentinization

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine deserpentinization(pm,tm,type_marc,t_mantle)
 
 Implicit none
 
 integer :: i
 double precision :: ps
 integer, intent(in) :: t_mantle
 double precision, intent(in) :: pm,tm
 integer, intent(inout) :: type_marc

 if(pm.ge.2.d09)then
   ps=-4.2D09*((tm-853.15D0)/145.d0)+6.2D09
   if(pm.gt.ps)type_marc=t_mantle
 else
   ps=-1.8D09*((tm-998.15D0)/(-225.d0))+2.d09
   if(pm.lt.ps)type_marc=t_mantle
 endif

 end subroutine deserpentinization

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine oceanization(pm,tm,type_marc,t_oc)
 
 Implicit none
 
 double precision :: ps
 integer, intent(in) :: t_oc
 double precision, intent(in) :: pm,tm
 integer, intent(inout) :: type_marc

 if(pm.ge.3.d09)then
   ps=-6.d09*((tm-1323.15D0)/(-330.d0))+9.d09
   if(pm.gt.ps)type_marc=t_oc
 elseif(pm.lt.3.d09.and.pm.ge.1.6D09)then
   ps=-1.4D09*((tm-993.15D0)/(-43.d0))+3.d09
   if(pm.gt.ps)type_marc=t_oc
 elseif(pm.lt.1.6D09.and.pm.ge.1.d09)then
   ps=-0.6D09*((tm-950.15D0)/13.d0)+1.6D09
   if(pm.lt.ps)type_marc=t_oc
 elseif(pm.lt.1.d09.and.pm.ge.0.5D09)then
   ps=-0.5D09*((tm-963.15D0)/20.d0)+1.d09
   if(pm.lt.ps)type_marc=t_oc
 elseif(pm.lt.0.5D09)then
   ps=-0.3D09*((tm-983.15D0)/116.85D0)+0.5D09
   if(pm.lt.ps)type_marc=t_oc
 endif

 end subroutine oceanization

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Output_nl_vtu(OUT_VEL,OUT_DIR,it,ic,elementi,nodi_elem,nodi,connessioni,x,y,Visc,Ptot,dPtot,Press_old,dPress,Vel0,dvel,&
 res,ndof,e2,OUT_MODEL,OUT_PHASE)

 Implicit none

 integer :: i,j
 double precision :: Vel(nodi*ndof)
 character(len=100) :: filename
 integer, intent(in) :: it,ic,nodi,elementi,nodi_elem,connessioni(elementi,nodi_elem),ndof
 double precision, intent(in) :: x(nodi),y(nodi),Ptot(nodi),Visc(elementi),dPtot(nodi),res(nodi*ndof),Press_old(elementi),&
 dPress(elementi),e2(elementi),Vel0(nodi*ndof),dvel(nodi*ndof)

 logical, intent(in) :: OUT_VEL
 character(len=*), intent(in) :: OUT_DIR,OUT_MODEL,OUT_PHASE

 if(OUT_VEL)then
   Vel=Vel0*1.d02*365.d0*24.d0*3600.d0
 else
   Vel=Vel0
 endif

 write(filename,'("/Convergence.",I2.2,".",I3.3,".vtu")')it,ic
 open(unit=1,file=TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'//TRIM(OUT_PHASE)//filename,status='unknown',form='formatted')
 rewind(1)

 write(1,*) '<VTKFile type="UnstructuredGrid" version="0.1" byte_order="BigEndian">'
 write(1,*) '<UnstructuredGrid>'
 write(1,*) '<Piece NumberOfPoints="',nodi,'" NumberOfCells="',elementi,'">'

 write(1,*) '<PointData Scalars="scalars">'
 write(1,*) '<DataArray type="Float64" NumberOfComponents="3" Name="Velocity" Format="ascii">'
 do i=1,nodi
   write(1,*) Vel(i*2-1),Vel(i*2),0.0
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" NumberOfComponents="3" Name="Diff. Velocity" Format="ascii">'
 do i=1,nodi
   write(1,*) dVel(i*2-1),dVel(i*2),0.0
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" NumberOfComponents="3" Name="Residual" Format="ascii">'
 do i=1,nodi
   write(1,*) res(i*2-1),res(i*2),0.0
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" Name="Smoothed Pressure" Format="ascii">'
 do i=1,nodi
   write(1,*) Ptot(i)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" Name="Diff. Smoothed Pressure" Format="ascii">'
 do i=1,nodi
   write(1,*) dPtot(i)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '</PointData>'
 write(1,*) '<Points>'
 write(1,*) '<DataArray type="Float64" NumberOfComponents="3" Format="ascii">'
 do i=1,nodi
   write(1,*) x(i),y(i),0.d0
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '</Points>'

 write(1,*) '<CellData Scalars="scalars">'
 write(1,*) '<DataArray type="Float64" Name="Elemental pressure" Format="ascii">'
 do i=1,elementi
   write(1,*) Press_old(i)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" Name="Diff. elem. pressure" Format="ascii">'
 do i=1,elementi
   write(1,*) dPress(i)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" Name="Strain Rates" Format="ascii">'
 do i=1,elementi
   write(1,*) e2(i)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" Name="Viscosity" Format="ascii">'
 do i=1,elementi
   write(1,*) Visc(i)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '</CellData>'
 write(1,*) '<Cells>'
 write(1,*) '<DataArray type="Int32" Name="connectivity" Format="ascii">'
 do i=1,elementi
   write(1,*) (connessioni(i,j)-1,j=1,nodi_elem)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Int32" Name="offsets" Format="ascii">'
 write(1,*) (i*4,i=1,elementi)
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Int32" Name="types" Format="ascii">'
 write(1,*) (9,i=1,elementi)
 write(1,*) '</DataArray>'
 write(1,*) '</Cells>'
 write(1,*) '</Piece>'
 write(1,*) '</UnstructuredGrid>'
 write(1,*) '</VTKFile>'
 close(1)

 end subroutine Output_nl_vtu

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Output_nl(OUT_VEL,OUT_DIR,it,ic,it_max,res,vel,press,Pn_min,Pn_max,Pe_min,Pe_max,visc_min,visc_max,Vx0_min,Vx0_max,&
 Vy0_min,Vy0_max,OUT_MODEL,OUT_PHASE)

 implicit none

 double precision :: Vx_min,Vx_max,Vy_min,Vy_max
 integer, intent(in) :: it,ic,it_max
 double precision, intent(in) :: res,press,Pn_min,Pn_max,Pe_min,Pe_max,visc_min,visc_max,vel,Vx0_min,Vx0_max,Vy0_min,Vy0_max
 character(len=*), intent(in) :: OUT_DIR,OUT_MODEL,OUT_PHASE
 logical, intent(in) :: OUT_VEL

 if(OUT_VEL)then
   Vx_min=Vx0_min*1.d02*365.d0*24.d0*3600.d0
   Vy_min=Vy0_min*1.d02*365.d0*24.d0*3600.d0
   Vx_max=Vx0_max*1.d02*365.d0*24.d0*3600.d0
   Vy_max=Vy0_max*1.d02*365.d0*24.d0*3600.d0
 else
   Vx_min=Vx0_min
   Vx_max=Vx0_max
   Vy_min=Vy0_min
   Vy_max=Vy0_max
 endif

 if(it.eq.1.and.ic.eq.1)then
   open(unit=1,file=TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'//TRIM(OUT_PHASE)//'/Residuals.txt',status='replace')
   open(unit=2,file=TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'//TRIM(OUT_PHASE)//'/minmax.txt',status='replace')
 else
   open(unit=1,file=TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'//TRIM(OUT_PHASE)//'/Residuals.txt',status='old',position='append')
   open(unit=2,file=TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'//TRIM(OUT_PHASE)//'/minmax.txt',status='old',position='append')
 endif
 write(1,*)dble(it)+dble(ic)/(1.5D0*it_max),res,vel,press
 write(2,*)dble(it)+dble(ic)/(1.5D0*it_max),Pn_min,Pn_max,Pe_min,Pe_max,visc_min,visc_max,Vx_min,Vx_max,Vy_min,Vy_max
 close(1)
 close(2)

 end subroutine Output_nl

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Output_markers(OUT_DIR,x_marc,y_marc,n_marc,type_marc,VV,marcatori,Pmarc,Tmarc,W_b,W_f,melt_fraction,W_m,e2t_ist,&
 Visc_m,name,tempo,OUT_MODEL,OUT_PHASE,melting,power_law,solver_T,idratazione,theta,thetav,thetap,theta_r_v,theta_r_p,eps1_v,&
 eps2_v,eps1_p,eps2_p,spin)

 use netcdf
 Implicit none

 character(len=500) :: filename
 integer :: ncid,dim_marc,ierr,idn,xn,yn,tyn,tn,pn,e2n,e1pn,e1vn,e2pn,e2vn,vn,vvn,mn,wbn,wfn,wmn,thn,thvn,thpn,thrpn,thrvn,spn
 character(len=*), intent(in) :: OUT_DIR,OUT_MODEL,OUT_PHASE
 logical, intent(in) :: melting,power_law,solver_T,idratazione
 integer, intent(in) :: name,marcatori,n_marc(marcatori),type_marc(marcatori),VV(marcatori)
 double precision, intent(in) :: x_marc(marcatori),y_marc(marcatori),Pmarc(marcatori),W_m(marcatori),Tmarc(marcatori),tempo,&
 W_b(marcatori),W_f(marcatori),melt_fraction(marcatori),e2t_ist(marcatori),Visc_m(marcatori),theta(marcatori),thetav(marcatori),&
 thetap(marcatori),theta_r_v(marcatori),theta_r_p(marcatori),eps1_v(marcatori),eps2_v(marcatori),eps1_p(marcatori),&
 eps2_p(marcatori),spin(marcatori)

 write(filename,'(A,"/Markers.",I5.5,".nc")') trim(out_dir)//'/'//trim(out_model)//'/'//trim(out_phase)//'/Solution/Markers_nc',name

 ierr=nf90_create(filename,OR(NF90_CLOBBER,NF90_NETCDF4),ncid);call check(ierr)

 ierr=nf90_put_att(ncid,NF90_GLOBAL,"Time_(Myr)",tempo);call check(ierr)

 ierr=nf90_def_dim(ncid,'Markers',marcatori,dim_marc);call check(ierr)

 ierr=nf90_def_var(ncid,'id',NF90_INT,dim_marc,idn);call check(ierr)
 ierr=nf90_put_att(ncid,idn,"units","-");call check(ierr)
 ierr=nf90_put_att(ncid,idn,"long_name","Marker ID"); call check(ierr)
 ierr=nf90_def_var(ncid,'X_marc',NF90_DOUBLE,dim_marc,xn);call check(ierr)
 ierr=nf90_put_att(ncid,xn,"units","m");call check(ierr)
 ierr=nf90_put_att(ncid,xn,"long_name","Marker coordinate X"); call check(ierr)
 ierr=nf90_def_var(ncid,'Y_marc',NF90_DOUBLE,dim_marc,yn);call check(ierr)
 ierr=nf90_put_att(ncid,yn,"units","m");call check(ierr)
 ierr=nf90_put_att(ncid,yn,"long_name","Marker coordinate Y"); call check(ierr)
 ierr=nf90_def_var(ncid,'type',NF90_INT,dim_marc,tyn);call check(ierr)
 ierr=nf90_put_att(ncid,tyn,"units","-");call check(ierr)
 ierr=nf90_put_att(ncid,tyn,"long_name","Material"); call check(ierr)
 ierr=nf90_def_var(ncid,'e2t',NF90_DOUBLE,dim_marc,e2n);call check(ierr)
 ierr=nf90_put_att(ncid,e2n,"units","1/s");call check(ierr)
 ierr=nf90_put_att(ncid,e2n,"long_name","Strain rate"); call check(ierr)
 ierr=nf90_def_var(ncid,'spin',NF90_DOUBLE,dim_marc,spn);call check(ierr)
 ierr=nf90_put_att(ncid,spn,"units","1/s");call check(ierr)
 ierr=nf90_put_att(ncid,spn,"long_name","Spin"); call check(ierr)
 ierr=nf90_def_var(ncid,'e1pt',NF90_DOUBLE,dim_marc,e1pn);call check(ierr)
 ierr=nf90_put_att(ncid,e1pn,"units","-");call check(ierr)
 ierr=nf90_put_att(ncid,e1pn,"long_name","e1 plastic strain"); call check(ierr)
 ierr=nf90_def_var(ncid,'e1vt',NF90_DOUBLE,dim_marc,e1vn);call check(ierr)
 ierr=nf90_put_att(ncid,e1vn,"units","-");call check(ierr)
 ierr=nf90_put_att(ncid,e1vn,"long_name","e1 viscous strain"); call check(ierr)
 ierr=nf90_def_var(ncid,'e2pt',NF90_DOUBLE,dim_marc,e2pn);call check(ierr)
 ierr=nf90_put_att(ncid,e2pn,"units","-");call check(ierr)
 ierr=nf90_put_att(ncid,e2pn,"long_name","e2 plastic strain"); call check(ierr)
 ierr=nf90_def_var(ncid,'e2vt',NF90_DOUBLE,dim_marc,e2vn);call check(ierr)
 ierr=nf90_put_att(ncid,e2vn,"units","-");call check(ierr)
 ierr=nf90_put_att(ncid,e2vn,"long_name","e2 viscous strain"); call check(ierr)
 ierr=nf90_def_var(ncid,'Visc',NF90_DOUBLE,dim_marc,vn);call check(ierr)
 ierr=nf90_put_att(ncid,vn,"units","Pa s");call check(ierr)
 ierr=nf90_put_att(ncid,vn,"long_name","Viscosity"); call check(ierr)
 ierr=nf90_def_var(ncid,'Press',NF90_DOUBLE,dim_marc,pn);call check(ierr)
 ierr=nf90_put_att(ncid,pn,"units","Pa");call check(ierr)
 ierr=nf90_put_att(ncid,pn,"long_name","Pressure"); call check(ierr)
 ierr=nf90_def_var(ncid,'theta',NF90_DOUBLE,dim_marc,thn);call check(ierr)
 ierr=nf90_put_att(ncid,thn,"units","°");call check(ierr)
 ierr=nf90_put_att(ncid,thn,"long_name","Strain rate angle"); call check(ierr)
 ierr=nf90_def_var(ncid,'theta_p',NF90_DOUBLE,dim_marc,thpn);call check(ierr)
 ierr=nf90_put_att(ncid,thpn,"units","°");call check(ierr)
 ierr=nf90_put_att(ncid,thpn,"long_name","e1 plastic strain angle"); call check(ierr)
 ierr=nf90_def_var(ncid,'theta_v',NF90_DOUBLE,dim_marc,thvn);call check(ierr)
 ierr=nf90_put_att(ncid,thvn,"units","°");call check(ierr)
 ierr=nf90_put_att(ncid,thvn,"long_name","e1 viscous strain angle"); call check(ierr)
 ierr=nf90_def_var(ncid,'theta_r_p',NF90_DOUBLE,dim_marc,thrpn);call check(ierr)
 ierr=nf90_put_att(ncid,thrpn,"units","°");call check(ierr)
 ierr=nf90_put_att(ncid,thrpn,"long_name","Plastic rigid rotation angle"); call check(ierr)
 ierr=nf90_def_var(ncid,'theta_r_v',NF90_DOUBLE,dim_marc,thrvn);call check(ierr)
 ierr=nf90_put_att(ncid,thrvn,"units","°");call check(ierr)
 ierr=nf90_put_att(ncid,thrvn,"long_name","Viscous rigid rotation angle"); call check(ierr)
 if(solver_T)then
   ierr=nf90_def_var(ncid,'Temp',NF90_DOUBLE,dim_marc,tn);call check(ierr)
   ierr=nf90_put_att(ncid,tn,"units","K");call check(ierr)
   ierr=nf90_put_att(ncid,tn,"long_name","Temperature"); call check(ierr)
 endif
 if(power_law)then
   ierr=nf90_def_var(ncid,'VV',NF90_DOUBLE,dim_marc,vvn);call check(ierr)
   ierr=nf90_put_att(ncid,vvn,"units","-");call check(ierr)
   ierr=nf90_put_att(ncid,vvn,"long_name","Deformation"); call check(ierr)
 endif
 if(melting)then
   ierr=nf90_def_var(ncid,'melt',NF90_DOUBLE,dim_marc,mn);call check(ierr)
   ierr=nf90_put_att(ncid,mn,"units","%");call check(ierr)
   ierr=nf90_put_att(ncid,mn,"long_name","Melt fraction"); call check(ierr)
 endif
 if(idratazione)then
   ierr=nf90_def_var(ncid,'W_b',NF90_DOUBLE,dim_marc,wbn);call check(ierr)
   ierr=nf90_put_att(ncid,wbn,"units","%");call check(ierr)
   ierr=nf90_put_att(ncid,wbn,"long_name","Bound water"); call check(ierr)
   ierr=nf90_def_var(ncid,'W_f',NF90_DOUBLE,dim_marc,wfn);call check(ierr)
   ierr=nf90_put_att(ncid,wfn,"units","%");call check(ierr)
   ierr=nf90_put_att(ncid,wfn,"long_name","Free water"); call check(ierr)
   ierr=nf90_def_var(ncid,'W_m',NF90_DOUBLE,dim_marc,wmn);call check(ierr)
   ierr=nf90_put_att(ncid,wmn,"units","%");call check(ierr)
   ierr=nf90_put_att(ncid,wmn,"long_name","Melt water"); call check(ierr)
 endif  

 ierr = nf90_enddef(ncid);call check(ierr)

 ierr=nf90_put_var(ncid,idn,n_marc);call check(ierr)
 ierr=nf90_put_var(ncid,xn,x_marc);call check(ierr)
 ierr=nf90_put_var(ncid,yn,y_marc);call check(ierr)
 ierr=nf90_put_var(ncid,tyn,type_marc);call check(ierr)
 ierr=nf90_put_var(ncid,e2n,e2t_ist);call check(ierr)
 ierr=nf90_put_var(ncid,spn,spin);call check(ierr)
 ierr=nf90_put_var(ncid,e1pn,eps1_p);call check(ierr)
 ierr=nf90_put_var(ncid,e1vn,eps1_v);call check(ierr)
 ierr=nf90_put_var(ncid,e2pn,eps2_p);call check(ierr)
 ierr=nf90_put_var(ncid,e2vn,eps2_v);call check(ierr)
 ierr=nf90_put_var(ncid,vn,Visc_m);call check(ierr)
 ierr=nf90_put_var(ncid,thn,theta);call check(ierr)
 ierr=nf90_put_var(ncid,thpn,thetap);call check(ierr)
 ierr=nf90_put_var(ncid,thvn,thetav);call check(ierr)
 ierr=nf90_put_var(ncid,thrpn,theta_r_p);call check(ierr)
 ierr=nf90_put_var(ncid,thrvn,theta_r_v);call check(ierr)
 if(solver_T)ierr=nf90_put_var(ncid,tn,tmarc);call check(ierr)
 ierr=nf90_put_var(ncid,pn,pmarc);call check(ierr)
 if(idratazione)then
   ierr=nf90_put_var(ncid,wbn,W_b);call check(ierr)
   ierr=nf90_put_var(ncid,wfn,W_f);call check(ierr)
   ierr=nf90_put_var(ncid,wmn,W_m);call check(ierr)
 endif
 if(melting)ierr=nf90_put_var(ncid,mn,melt_fraction);call check(ierr)
 if(power_law)ierr=nf90_put_var(ncid,vvn,vv);call check(ierr)

 ierr=nf90_close(ncid);call check(ierr)

 end subroutine Output_markers

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Output_solution(OUT_VEL,OUT_DIR,elementi,nodi_elem,nodi,connessioni,x,y,x_elem,y_elem,Temp,Vx0,Vy0,v0,Cp,Visc,Rho,Kc,&
 Telem,Ptot,Pdiff,s2,Hr,Hs,Hd,tempo,alpha,melting,phase_changes,comp,OUT_TYPE,nt,OUT_FILE_nb,it,q_x,q_y,power_law,teta,cohe,&
 eps1_p_elem,eps1_v_elem,type_elem,def_elem,shear,adiabatic,solver_T,melt_elem,OUT_MODEL,OUT_PHASE,w_b_elem,W_e,element_type,dt,&
 t_final,idratazione,nodi_x,nodi_y,elem_x,elem_y,dirx,diry,e_1,theta,Einc,theta_v_elem,theta_p_elem,eps2_p_elem,eps2_v_elem,&
 theta_rv_elem,theta_rp_elem,spin_elem)

 use netcdf
 Implicit none

 character(len=500) :: file,filename_vtu,pvdfile
 integer :: i,j,name,ncid,ierr,xn,yn,vxn,vyn,tn,tpn,opn,xe,ye,rhe,ce,de,she,tee,te,ve,shhe,ahe,se,hfxe,hfye,pse,vse,ps2e,vs2e,&
 me,dee,fae,coe,mfe,nme,wbe,wfe,indice,dim_node(2),dim_node_x,dim_node_y,ngrp,egrp,dim_elem(2),dim_elem_x,dim_elem_y,&
 type_elem_e(elem_x,elem_y),def_elem_e(elem_x,elem_y),mee,the,thep,thev,therv,therp,spe
 double precision :: Vx(nodi),Vy(nodi),x_m(nodi_x,nodi_y),y_m(nodi_x,nodi_y),temp_m(nodi_x,nodi_y),Vx_m(nodi_x,nodi_y),&
 Vy_m(nodi_x,nodi_y),Ptot_m(nodi_x,nodi_y),Pdiff_m(nodi_x,nodi_y),x_e(elem_x,elem_y),y_e(elem_x,elem_y),rho_e(elem_x,elem_y),&
 kc_e(elem_x,elem_y),visc_e(elem_x,elem_y),s2_e(elem_x,elem_y),eps1_p_elem_e(elem_x,elem_y),eps1_v_elem_e(elem_x,elem_y),&
 hr_e(elem_x,elem_y),q_x_e(elem_x,elem_y),q_y_e(elem_x,elem_y),hs_e(elem_x,elem_y),hd_e(elem_x,elem_y),teta_e(elem_x,elem_y),&
 cohe_e(elem_x,elem_y),melt_elem_e(elem_x,elem_y),cp_e(elem_x,elem_y),alpha_e(elem_x,elem_y),w_b_elem_e(elem_x,elem_y),&
 w_e_e(elem_x,elem_y),theta_e(elem_x,elem_y),e_1_e(elem_x,elem_y),theta_v_e(elem_x,elem_y),theta_p_e(elem_x,elem_y),&
 eps2_p_elem_e(elem_x,elem_y),eps2_v_elem_e(elem_x,elem_y),theta_rv_e(elem_x,elem_y),theta_rp_e(elem_x,elem_y),spin_e(elem_x,elem_y)

 character(len=*), intent(in) :: OUT_DIR,OUT_MODEL,OUT_PHASE
 logical, intent(in) :: OUT_VEL,melting,phase_changes,OUT_TYPE,power_law,shear,adiabatic,solver_T,idratazione
 integer, intent(in) :: it,nodi,elementi,nodi_elem,connessioni(elementi,nodi_elem),nodi_x,nodi_y,comp(elementi),OUT_FILE_nb,&
 type_elem(elementi),def_elem(elementi),element_type,elem_x,elem_y

 double precision, intent(in) :: x(nodi),y(nodi),x_elem(elementi),y_elem(elementi),Temp(nodi),Vx0(nodi),Vy0(nodi),tempo,dt,t_final,&
 v0,Cp(elementi),s2(elementi),Visc(elementi),Rho(elementi),Telem(elementi),Pdiff(nodi),Hr(elementi),Hs(elementi),Hd(elementi),&
 Kc(elementi),alpha(elementi),Ptot(nodi),q_x(elementi),q_y(elementi),teta(elementi),cohe(elementi),eps1_p_elem(elementi),&
 eps1_v_elem(elementi),melt_elem(elementi),w_b_elem(elementi),W_e(elementi),dirx(elementi),diry(elementi),e_1(elementi),&
 theta(elementi),Einc(elementi),theta_v_elem(elementi),theta_p_elem(elementi),eps2_p_elem(elementi),eps2_v_elem(elementi),&
 theta_rv_elem(elementi),theta_rp_elem(elementi),spin_elem(elementi)

 integer, intent(inout) :: nt

 if(OUT_VEL)then
   Vx=Vx0*v0*1.d02*365.d0*24.d0*3600.d0
   Vy=Vy0*v0*1.d02*365.d0*24.d0*3600.d0
 else
   Vx=Vx0
   Vy=Vy0
 endif
 name=nt

 do j=1,nodi_y
   do i=1,nodi_x
     indice=nodi_x*(j-1)+i
     x_m(i,j)=x(indice)
     y_m(i,j)=y(indice)
     Vx_m(i,j)=Vx(indice)
     Vy_m(i,j)=Vy(indice)
     Ptot_m(i,j)=Ptot(indice)
     Pdiff_m(i,j)=Pdiff(indice)
     temp_m(i,j)=temp(indice)
   enddo
 enddo

 do j=1,elem_y
   do i=1,elem_x
     indice=elem_x*(j-1)+i
     x_e(i,j)=x_elem(indice)
     y_e(i,j)=y_elem(indice)
     Kc_e(i,j)=Kc(indice)
     Rho_e(i,j)=Rho(indice)
     visc_e(i,j)=visc(indice)
     s2_e(i,j)=s2(indice)
     spin_e(i,j)=spin_elem(indice)
     eps1_p_elem_e(i,j)=eps1_p_elem(indice)
     eps2_p_elem_e(i,j)=eps2_p_elem(indice)
     eps1_v_elem_e(i,j)=eps1_v_elem(indice)
     eps2_v_elem_e(i,j)=eps2_v_elem(indice)
     type_elem_e(i,j)=type_elem(indice)
     hr_e(i,j)=hr(indice)
     q_x_e(i,j)=q_x(indice)
     q_y_e(i,j)=q_y(indice)
     hs_e(i,j)=hs(indice)
     hd_e(i,j)=hd(indice)
     def_elem_e(i,j)=def_elem(indice)
     teta_e(i,j)=teta(indice)
     cohe_e(i,j)=cohe(indice)
     melt_elem_e(i,j)=melt_elem(indice)
     cp_e(i,j)=cp(indice)
     alpha_e(i,j)=alpha(indice)
     w_b_elem_e(i,j)=w_b_elem(indice)
     w_e_e(i,j)=w_e(indice)
     theta_e(i,j)=theta(indice)
     e_1_e(i,j)=e_1(indice)
     theta_v_e(i,j)=theta_v_elem(indice)
     theta_p_e(i,j)=theta_p_elem(indice)
     theta_rv_e(i,j)=theta_rv_elem(indice)
     theta_rp_e(i,j)=theta_rp_elem(indice)
   enddo
 enddo

 write(file,'(A,"/Solution.",I5.5,".nc")') trim(out_dir)//'/'//trim(out_model)//'/'//trim(out_phase)//'/Solution/Solution_nc',name

 ierr=nf90_create(file,OR(NF90_CLOBBER,NF90_NETCDF4),ncid);call check(ierr)

 ierr=nf90_put_att(ncid,NF90_GLOBAL,"Time_(Myr)",tempo);call check(ierr)

 ierr=nf90_def_grp(ncid,'Nodes',ngrp);call check(ierr)
 ierr=nf90_def_dim(ngrp,'X_nodes',nodi_x,dim_node_x);call check(ierr)
 ierr=nf90_def_dim(ngrp,'Y_nodes',nodi_y,dim_node_y);call check(ierr)
 dim_node=(/dim_node_x,dim_node_y/)

 ierr=nf90_def_var(ngrp,'X_nodes',NF90_DOUBLE,dim_node,xn);call check(ierr)
 ierr=nf90_put_att(ngrp,xn,"units","m");call check(ierr)
 ierr=nf90_put_att(ngrp,xn,"long_name","Nodal X coordinate"); call check(ierr)
 ierr=nf90_def_var(ngrp,'Y_nodes',NF90_DOUBLE,dim_node,yn);call check(ierr)
 ierr=nf90_put_att(ngrp,yn,"units","m");call check(ierr)
 ierr=nf90_put_att(ngrp,yn,"long_name","Nodal Y coordinate"); call check(ierr)

 ierr=nf90_def_var(ngrp,'Vel_X',NF90_DOUBLE,dim_node,vxn);call check(ierr)
 ierr=nf90_put_att(ngrp,vxn,"units","cm/yr");call check(ierr)
 ierr=nf90_put_att(ngrp,vxn,"long_name","Velocity X"); call check(ierr)
 ierr=nf90_def_var(ngrp,'Vel_Y',NF90_DOUBLE,dim_node,vyn);call check(ierr)
 ierr=nf90_put_att(ngrp,vyn,"units","cm/yr");call check(ierr)
 ierr=nf90_put_att(ngrp,vyn,"long_name","Velocity Y"); call check(ierr)
 ierr=nf90_def_var(ngrp,'Tot_P',NF90_DOUBLE,dim_node,tpn);call check(ierr)
 ierr=nf90_put_att(ngrp,tpn,"units","Pa");call check(ierr)
 ierr=nf90_put_att(ngrp,tpn,"long_name","Total pressure"); call check(ierr)
 ierr=nf90_def_var(ngrp,'Over_P',NF90_DOUBLE,dim_node,opn);call check(ierr)
 ierr=nf90_put_att(ngrp,opn,"units","Pa");call check(ierr)
 ierr=nf90_put_att(ngrp,opn,"long_name","Overpressure"); call check(ierr)
 if(solver_T)then
   ierr=nf90_def_var(ngrp,'Temp',NF90_DOUBLE,dim_node,tn);call check(ierr)
   ierr=nf90_put_att(ngrp,tn,"units","K");call check(ierr)
   ierr=nf90_put_att(ngrp,tn,"long_name","Temperature"); call check(ierr)
 endif
 
 ierr=nf90_def_grp(ncid,"Elements",egrp);call check(ierr)
 ierr=nf90_def_dim(egrp,"X_elem",elem_x,dim_elem_x);call check(ierr)
 ierr=nf90_def_dim(egrp,"Y_elem",elem_y,dim_elem_y);call check(ierr)
 dim_elem=(/dim_elem_x,dim_elem_y/)
 ierr=nf90_def_var(egrp,'X_elem',NF90_DOUBLE,dim_elem,xe);call check(ierr)
 ierr=nf90_put_att(egrp,xe,"units","m");call check(ierr)
 ierr=nf90_put_att(egrp,xe,"long_name","Elemental X coordinate"); call check(ierr)
 ierr=nf90_def_var(egrp,'Y_elem',NF90_DOUBLE,dim_elem,ye);call check(ierr)
 ierr=nf90_put_att(egrp,ye,"units","m");call check(ierr)
 ierr=nf90_put_att(egrp,ye,"long_name","Elemental Y coordinate"); call check(ierr)
 ierr=nf90_def_var(egrp,'Cond',NF90_DOUBLE,dim_elem,ce);call check(ierr)
 ierr=nf90_put_att(egrp,ce,"units","W/m K");call check(ierr)
 ierr=nf90_put_att(egrp,ce,"long_name","Conductivity"); call check(ierr)
 ierr=nf90_def_var(egrp,'Dens',NF90_DOUBLE,dim_elem,de);call check(ierr)
 ierr=nf90_put_att(egrp,de,"units","kg/m3");call check(ierr)
 ierr=nf90_put_att(egrp,de,"long_name","Density"); call check(ierr)
 ierr=nf90_def_var(egrp,'Visc',NF90_DOUBLE,dim_elem,ve);call check(ierr)
 ierr=nf90_put_att(egrp,ve,"units","Pa s");call check(ierr)
 ierr=nf90_put_att(egrp,ve,"long_name","Viscosity"); call check(ierr)
 ierr=nf90_def_var(egrp,'Stress',NF90_DOUBLE,dim_elem,se);call check(ierr)
 ierr=nf90_put_att(egrp,se,"units","Pa");call check(ierr)
 ierr=nf90_put_att(egrp,se,"long_name","Stress"); call check(ierr)
 ierr=nf90_def_var(egrp,'max_pl_strain',NF90_DOUBLE,dim_elem,pse);call check(ierr)
 ierr=nf90_put_att(egrp,pse,"units","-");call check(ierr)
 ierr=nf90_put_att(egrp,pse,"long_name","e1 plastic strain"); call check(ierr)
 ierr=nf90_def_var(egrp,'max_visc_strain',NF90_DOUBLE,dim_elem,vse);call check(ierr)
 ierr=nf90_put_att(egrp,vse,"units","-");call check(ierr)
 ierr=nf90_put_att(egrp,vse,"long_name","e1 viscous strain"); call check(ierr)
 ierr=nf90_def_var(egrp,'min_pl_strain',NF90_DOUBLE,dim_elem,ps2e);call check(ierr)
 ierr=nf90_put_att(egrp,ps2e,"units","-");call check(ierr)
 ierr=nf90_put_att(egrp,ps2e,"long_name","e2 plastic strain"); call check(ierr)
 ierr=nf90_def_var(egrp,'min_visc_strain',NF90_DOUBLE,dim_elem,vs2e);call check(ierr)
 ierr=nf90_put_att(egrp,vs2e,"units","-");call check(ierr)
 ierr=nf90_put_att(egrp,vs2e,"long_name","e2 viscous strain"); call check(ierr)
 ierr=nf90_def_var(egrp,'Material',NF90_DOUBLE,dim_elem,me);call check(ierr)
 ierr=nf90_put_att(egrp,me,"units","-");call check(ierr)
 ierr=nf90_put_att(egrp,me,"long_name","Material"); call check(ierr)
 ierr=nf90_def_var(egrp,'theta',NF90_DOUBLE,dim_elem,the);call check(ierr)
 ierr=nf90_put_att(egrp,the,"units","°");call check(ierr)
 ierr=nf90_put_att(egrp,the,"long_name","Strain rate angle"); call check(ierr)
 ierr=nf90_def_var(egrp,'Str_rate',NF90_DOUBLE,dim_elem,mee);call check(ierr)
 ierr=nf90_put_att(egrp,mee,"units","1/s");call check(ierr)
 ierr=nf90_put_att(egrp,mee,"long_name","Strain rate"); call check(ierr)
 ierr=nf90_def_var(egrp,'Spin',NF90_DOUBLE,dim_elem,spe);call check(ierr)
 ierr=nf90_put_att(egrp,spe,"units","1/s");call check(ierr)
 ierr=nf90_put_att(egrp,spe,"long_name","Spin"); call check(ierr)
 ierr=nf90_def_var(egrp,'theta_v',NF90_DOUBLE,dim_elem,thev);call check(ierr)
 ierr=nf90_put_att(egrp,thev,"units","°");call check(ierr)
 ierr=nf90_put_att(egrp,thev,"long_name","e1 viscous strain angle"); call check(ierr)
 ierr=nf90_def_var(egrp,'theta_p',NF90_DOUBLE,dim_elem,thep);call check(ierr)
 ierr=nf90_put_att(egrp,thep,"units","°");call check(ierr)
 ierr=nf90_put_att(egrp,thep,"long_name","e1 plastic strain angle"); call check(ierr)
 ierr=nf90_def_var(egrp,'theta_rv',NF90_DOUBLE,dim_elem,therv);call check(ierr)
 ierr=nf90_put_att(egrp,therv,"units","°");call check(ierr)
 ierr=nf90_put_att(egrp,therv,"long_name","Viscous rigid rotation angle"); call check(ierr)
 ierr=nf90_def_var(egrp,'theta_rp',NF90_DOUBLE,dim_elem,therp);call check(ierr)
 ierr=nf90_put_att(egrp,therp,"units","°");call check(ierr)
 ierr=nf90_put_att(egrp,therp,"long_name","Plastic rigid rotation angle"); call check(ierr)
 if(solver_T)then
   ierr=nf90_def_var(egrp,'Rad_en',NF90_DOUBLE,dim_elem,rhe);call check(ierr)
   ierr=nf90_put_att(egrp,rhe,"units","W/m3");call check(ierr)
   ierr=nf90_put_att(egrp,rhe,"long_name","Radiogenic energy"); call check(ierr)
   ierr=nf90_def_var(egrp,'Heat_flux_X',NF90_DOUBLE,dim_elem,hfxe);call check(ierr)
   ierr=nf90_put_att(egrp,hfxe,"units","W/m2");call check(ierr)
   ierr=nf90_put_att(egrp,hfxe,"long_name","Heat flux X"); call check(ierr)
   ierr=nf90_def_var(egrp,'Heat_flux_Y',NF90_DOUBLE,dim_elem,hfye);call check(ierr)
   ierr=nf90_put_att(egrp,hfye,"units","W/m2");call check(ierr)
   ierr=nf90_put_att(egrp,hfye,"long_name","Heat flux Y"); call check(ierr)
 endif
 if(solver_t.and.shear)then
   ierr=nf90_def_var(egrp,'Sh_heating',NF90_DOUBLE,dim_elem,shhe);call check(ierr)
   ierr=nf90_put_att(egrp,shhe,"units","W/m3");call check(ierr)
   ierr=nf90_put_att(egrp,shhe,"long_name","Shear heating"); call check(ierr)
 endif
 if(solver_t.and.adiabatic)then
   ierr=nf90_def_var(egrp,'Ad_heating',NF90_DOUBLE,dim_elem,ahe);call check(ierr)
   ierr=nf90_put_att(egrp,ahe,"units","W/m3");call check(ierr)
   ierr=nf90_put_att(egrp,ahe,"long_name","Adiabatic heating"); call check(ierr)
 endif
 if(power_law)then
   ierr=nf90_def_var(egrp,'Def',NF90_DOUBLE,dim_elem,dee);call check(ierr)
   ierr=nf90_put_att(egrp,dee,"units","-");call check(ierr)
   ierr=nf90_put_att(egrp,dee,"long_name","Deformation type"); call check(ierr)
   ierr=nf90_def_var(egrp,'Fr_angle',NF90_DOUBLE,dim_elem,fae);call check(ierr)
   ierr=nf90_put_att(egrp,fae,"units","°");call check(ierr)
   ierr=nf90_put_att(egrp,fae,"long_name","Friction angle"); call check(ierr)
   ierr=nf90_def_var(egrp,'Cohe',NF90_DOUBLE,dim_elem,coe);call check(ierr)
   ierr=nf90_put_att(egrp,coe,"units","MPa");call check(ierr)
   ierr=nf90_put_att(egrp,coe,"long_name","Cohesion"); call check(ierr)
 endif
 if(melting)then
   ierr=nf90_def_var(egrp,'Melt_frac',NF90_DOUBLE,dim_elem,mfe);call check(ierr)
   ierr=nf90_put_att(egrp,mfe,"units","%");call check(ierr)
   ierr=nf90_put_att(egrp,mfe,"long_name","Melt fraction"); call check(ierr)
 endif
 if(phase_changes.or.melting)then
   ierr=nf90_def_var(egrp,'Sp_heat',NF90_DOUBLE,dim_elem,she);call check(ierr)
   ierr=nf90_put_att(egrp,she,"units","m2 K/s2");call check(ierr)
   ierr=nf90_put_att(egrp,she,"long_name","Specific heat"); call check(ierr)
   ierr=nf90_def_var(egrp,'Therm_exp',NF90_DOUBLE,dim_elem,tee);call check(ierr)
   ierr=nf90_put_att(egrp,tee,"units","1/K");call check(ierr)
   ierr=nf90_put_att(egrp,tee,"long_name","Thermal expansion"); call check(ierr)
 endif
 if(idratazione)then
   ierr=nf90_def_var(egrp,'Water_b',NF90_DOUBLE,dim_elem,wbe);call check(ierr)
   ierr=nf90_put_att(egrp,wbe,"units","%");call check(ierr)
   ierr=nf90_put_att(egrp,wbe,"long_name","Water bounded"); call check(ierr)
   ierr=nf90_def_var(egrp,'Water_f',NF90_DOUBLE,dim_elem,wfe);call check(ierr)
   ierr=nf90_put_att(egrp,wfe,"units","%");call check(ierr)
   ierr=nf90_put_att(egrp,wfe,"long_name","Water free"); call check(ierr)
 endif  

 ierr = nf90_enddef(egrp);call check(ierr)

 ierr=nf90_put_var(ngrp,xn,x_m);call check(ierr)
 ierr=nf90_put_var(ngrp,yn,y_m);call check(ierr)
 ierr=nf90_put_var(ngrp,vxn,Vx_m);call check(ierr)
 ierr=nf90_put_var(ngrp,vyn,Vy_m);call check(ierr)
 ierr=nf90_put_var(ngrp,tpn,Ptot_m);call check(ierr)
 ierr=nf90_put_var(ngrp,opn,Pdiff_m);call check(ierr)
 if(solver_T)ierr=nf90_put_var(ngrp,tn,Temp_m);call check(ierr)
 ierr=nf90_put_var(egrp,xe,x_e);call check(ierr)
 ierr=nf90_put_var(egrp,ye,y_e);call check(ierr)
 ierr=nf90_put_var(egrp,ce,Kc_e);call check(ierr)
 ierr=nf90_put_var(egrp,de,Rho_e);call check(ierr)
 ierr=nf90_put_var(egrp,ve,Visc_e);call check(ierr)
 ierr=nf90_put_var(egrp,se,s2_e);call check(ierr)
 ierr=nf90_put_var(egrp,pse,eps1_p_elem_e);call check(ierr)
 ierr=nf90_put_var(egrp,vse,eps1_v_elem_e);call check(ierr)
 ierr=nf90_put_var(egrp,ps2e,eps2_p_elem_e);call check(ierr)
 ierr=nf90_put_var(egrp,vs2e,eps2_v_elem_e);call check(ierr)
 ierr=nf90_put_var(egrp,me,type_elem_e);call check(ierr)
 ierr=nf90_put_var(egrp,the,theta_e);call check(ierr)
 ierr=nf90_put_var(egrp,mee,e_1_e);call check(ierr)
 ierr=nf90_put_var(egrp,spe,spin_e);call check(ierr)
 ierr=nf90_put_var(egrp,thev,theta_v_e);call check(ierr)
 ierr=nf90_put_var(egrp,thep,theta_p_e);call check(ierr)
 ierr=nf90_put_var(egrp,therv,theta_rv_e);call check(ierr)
 ierr=nf90_put_var(egrp,therp,theta_rp_e);call check(ierr)
 if(solver_T)then
   ierr=nf90_put_var(egrp,rhe,Hr_e);call check(ierr)
   ierr=nf90_put_var(egrp,hfxe,q_x_e);call check(ierr)
   ierr=nf90_put_var(egrp,hfye,q_y_e);call check(ierr)
 endif
 if(solver_t.and.shear)ierr=nf90_put_var(egrp,shhe,hs_e);call check(ierr)
 if(solver_t.and.adiabatic)ierr=nf90_put_var(egrp,ahe,hd_e);call check(ierr)
 if(power_law)then
   ierr=nf90_put_var(egrp,dee,def_elem_e);call check(ierr)
   ierr=nf90_put_var(egrp,fae,teta_e);call check(ierr)
   ierr=nf90_put_var(egrp,coe,cohe_e);call check(ierr)
 endif
 if(melting)ierr=nf90_put_var(egrp,mfe,melt_elem_e);call check(ierr)
 if(phase_changes.or.melting)then
   ierr=nf90_put_var(egrp,she,cp_e);call check(ierr)
   ierr=nf90_put_var(egrp,tee,alpha_e);call check(ierr)
 endif
 if(idratazione)then
   ierr=nf90_put_var(egrp,wbe,W_b_elem_e);call check(ierr)
   ierr=nf90_put_var(egrp,wfe,W_e_e);call check(ierr)
 endif 

 ierr=nf90_close(ncid);call check(ierr)

 write(file,'(A,"/Solution_ascii.",I5.5,".vtu")') trim(out_dir)//'/'//trim(out_model)//'/'//trim(out_phase)//&
 '/Solution/Solution_vtu',name
 open(unit=1,file=file,status='unknown',form='formatted')

 write(1,100) tempo
 write(1,*) '<UnstructuredGrid>'
 write(1,*) '<Piece NumberOfPoints="',nodi,'" NumberOfCells="',elementi,'">'

 write(1,*) '<PointData Scalars="scalars">'
 write(1,*) '<DataArray type="Float64" NumberOfComponents="3" Name="Velocity [cm/yr]" Format="ascii">'
 do i=1,nodi
   write(1,*) Vx(i),Vy(i),0.0
 enddo
 if(solver_T)then
   write(1,*) '</DataArray>'
   write(1,*) '<DataArray type="Float64" Name="Temperature [K]" Format="ascii">'
   do i=1,nodi
     write(1,*) Temp(i)
   enddo
 endif
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" Name="Total pressure [Pa]" Format="ascii">'
 do i=1,nodi
   write(1,*) Ptot(i)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" Name="Overpressure [Pa]" Format="ascii">'
 do i=1,nodi
   write(1,*) Pdiff(i)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '</PointData>'
 write(1,*) '<Points>'
 write(1,*) '<DataArray type="Float64" NumberOfComponents="3" Format="ascii">'
 do i=1,nodi
   write(1,*) x(i),y(i),0.d0
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '</Points>'
 write(1,*) '<CellData Scalars="scalars">'
 write(1,*) '<DataArray type="Float64" Name="Density [kg/m3]" Format="ascii">'
 do i=1,elementi
   write(1,*) Rho(i)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" Name="Viscosity [Pa s]" Format="ascii">'
 do i=1,elementi
   write(1,*) Visc(i)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" Name="Stress [Pa]" Format="ascii">'
 do i=1,elementi
   write(1,*) s2(i)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" Name="Number of Markers [-]" Format="ascii">'
 do i=1,elementi
   write(1,*) comp(i)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" Name="Strain rate [1/s]" Format="ascii">'
 do i=1,elementi
   write(1,*) e_1(i)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" Name="Spin [1/s]" Format="ascii">'
 do i=1,elementi
   write(1,*) spin_elem(i)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" Name="Incomprimibility [-]" Format="ascii">'
 do i=1,elementi
   write(1,*) Einc(i)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" NumberOfComponents="3" Name="Strain rate direction [-]" Format="ascii">'
 do i=1,elementi
   write(1,*) dirx(i),diry(i),0.0
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" NumberOfComponents="3" Name="e1 viscous direction [-]" Format="ascii">'
 do i=1,elementi
   write(1,*) dcos(theta_v_elem(i)*acos(-1.d0)/180.d0),dsin(theta_v_elem(i)*acos(-1.d0)/180.d0),0.0
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" NumberOfComponents="3" Name="e1 plastic direction [-]" Format="ascii">'
 do i=1,elementi
   write(1,*) dcos(theta_p_elem(i)*acos(-1.d0)/180.d0),dsin(theta_p_elem(i)*acos(-1.d0)/180.d0),0.0
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" Name="Angle viscous rigid rotation [°]" Format="ascii">'
 do i=1,elementi
   write(1,*) theta_rv_elem(i)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" Name="Angle plastic rigid rotation [°]" Format="ascii">'
 do i=1,elementi
   write(1,*) theta_rp_elem(i)
 enddo
 if(solver_t.and.shear)then
   write(1,*) '</DataArray>'
   write(1,*) '<DataArray type="Float64" Name="Heating shear [W/m3]" Format="ascii">'
   do i=1,elementi
     write(1,*) Hs(i)
   enddo
 endif
 if(solver_t.and.adiabatic)then
   write(1,*) '</DataArray>'
   write(1,*) '<DataArray type="Float64" Name="Heating adiabatic [W/m3]" Format="ascii">'
   do i=1,elementi
     write(1,*) Hd(i)
   enddo
 endif
 if(solver_T)then
   write(1,*) '</DataArray>'
   write(1,*) '<DataArray type="Float64" Name="Heating radiogenic [W/m3]" Format="ascii">'
   do i=1,elementi
     write(1,*) Hr(i)
   enddo
   write(1,*) '</DataArray>'
   write(1,*) '<DataArray type="Float64" Name="Heating total [W/m3]" Format="ascii">'
   do i=1,elementi
     write(1,*) Hd(i)+Hs(i)+Hr(i)
   enddo
   write(1,*) '</DataArray>'
   write(1,*) '<DataArray type="Float64" Name="Heat flux X [W/m2]" Format="ascii">'
   do i=1,elementi
     write(1,*) q_x(i)
   enddo
   write(1,*) '</DataArray>'
   write(1,*) '<DataArray type="Float64" Name="Heat flux Y [W/m2]" Format="ascii">'
   do i=1,elementi
     write(1,*) q_y(i)
   enddo
 endif
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" Name="Material [-]" Format="ascii">'
 do i=1,elementi
   write(1,*) type_elem(i)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" Name="e1 plastic strain [-]" Format="ascii">'
 do i=1,elementi
   write(1,*) eps1_p_elem(i)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" Name="e1 viscous strain [-]" Format="ascii">'
 do i=1,elementi
   write(1,*) eps1_v_elem(i)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" Name="e2 plastic strain [-]" Format="ascii">'
 do i=1,elementi
   write(1,*) eps2_p_elem(i)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Float64" Name="e2 viscous strain [-]" Format="ascii">'
 do i=1,elementi
   write(1,*) eps2_v_elem(i)
 enddo
 if(phase_changes.or.melting)then
   write(1,*) '</DataArray>'
   write(1,*) '<DataArray type="Float64" Name="Thermal expansion [1/K]" Format="ascii">'
   do i=1,elementi
     write(1,*) alpha(i)
   enddo
   write(1,*) '</DataArray>'
   write(1,*) '<DataArray type="Float64" Name="Specific heat [m2 K/s2]" Format="ascii">'
   do i=1,elementi
     write(1,*) Cp(i)
   enddo
 endif
 if(melting)then
   write(1,*) '</DataArray>'
   write(1,*) '<DataArray type="Float64" Name="Melt fraction [%]" Format="ascii">'
   do i=1,elementi
     write(1,*) melt_elem(i)
   enddo
 endif
 if(power_law)then
   write(1,*) '</DataArray>'
   write(1,*) '<DataArray type="Float64" Name="Cohesion [MPa]" Format="ascii">'
   do i=1,elementi
     write(1,*) cohe(i)
   enddo
   write(1,*) '</DataArray>'
   write(1,*) '<DataArray type="Float64" Name="Angle of friction [°]" Format="ascii">'
   do i=1,elementi
     write(1,*) teta(i)
   enddo
   write(1,*) '</DataArray>'
   write(1,*) '<DataArray type="Float64" Name="Deformation [-]" Format="ascii">'
   do i=1,elementi
     write(1,*) def_elem(i)
   enddo
 endif
 if(idratazione)then
   write(1,*) '</DataArray>'
   write(1,*) '<DataArray type="Float64" Name="Water bound [%]" Format="ascii">'
   do i=1,elementi
     write(1,*) w_b_elem(i)
   enddo
   write(1,*) '</DataArray>'
   write(1,*) '<DataArray type="Float64" Name="Water free [%]" Format="ascii">'
   do i=1,elementi
     write(1,*) W_e(i)
   enddo
 endif
 write(1,*) '</DataArray>'
 write(1,*) '</CellData>'
 write(1,*) '<Cells>'
 write(1,*) '<DataArray type="Int32" Name="connectivity" Format="ascii">'
 do i=1,elementi
   write(1,*) (connessioni(i,j)-1,j=1,nodi_elem)
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Int32" Name="offsets" Format="ascii">'
 write(1,*) (i*4,i=1,elementi)
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Int32" Name="types" Format="ascii">'
 write(1,*) (9,i=1,elementi)
 write(1,*) '</DataArray>'
 write(1,*) '</Cells>'
 write(1,*) '</Piece>'
 write(1,*) '</UnstructuredGrid>'
 write(1,*) '</VTKFile>'
 close(1)

 call execute_command_line("python3 ascii2binari.py " // trim(file) // " >> conversion_vtu.log 2>&1")

 pvdfile=trim(out_dir)//'/'//trim(out_model)//'/'//trim(out_phase)//'/Solution/Solution.pvd'
 call file_pvd(pvdfile,name,tempo)

 if(OUT_TYPE)nt=nt+1
 if(.not.OUT_TYPE.and.(it-1).eq.nt)nt=nt+OUT_FILE_nb

100 format('<VTKFile type="UnstructuredGrid" version="0.1" byte_order="BigEndian" time_myr="',f11.6,'">')

 end subroutine Output_solution

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine check(ierr)
 use netcdf
 integer, intent(in) :: ierr
 if(ierr /= nf90_noerr) then
   print *, trim(nf90_strerror(ierr))
   stop 1
 endif
 end subroutine check

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine file_pvd(pvdfile,name,tempo)
 character(len=*), intent(in) :: pvdfile
 integer, intent(in) :: name
 double precision, intent(in) :: tempo
 character(len=10) :: step_str,file_str
 integer :: iunit,ios
 character(len=256) :: line(3+nt)
 logical :: exist

 print *,nt

 inquire(file=pvdfile,exist=exist)
 if(.not.exist)then
   open(unit=1,file=pvdfile,status='new')
   write(1,100)
   write(1,*)'<VTKFile type="Collection" version="0.1" Byte_order="LittleEndian">'
   write(1,*)'  <Collection>'
   write(file_str,'(I5.5)')name
   if(tempo.lt.10.d0)then
     write(step_str,'(f7.5)')tempo
   elseif(tempo.ge.10.d0.and.tempo.lt.100.d0)then
     write(step_str,'(f7.4)')tempo
   elseif(tempo.ge.100.d0.and.tempo.lt.1000.d0)then
     write(step_str,'(f7.3)')tempo
   else
     write(step_str,'(f7.2)')tempo
   endif   
   write(1,*)'    <DataSet timestep="'//trim(adjustl(step_str))//'" file="Solution_vtu/Solution.'//trim(file_str)//'.vtu"/>'
   write(1,*)'  </Collection>'
   write(1,*)'</VTKFile>'
   close(1)
 else
   open(unit=1,file=pvdfile,status='old')
   do i=1,3+nt
     read(1,'(A)')line(i)
   enddo
   close(1)
   open(unit=1,file=pvdfile,status='replace')
   do i=1,3+nt
     write(1,'(A)')TRIM(line(i))
   enddo
   write(file_str,'(I5.5)')name
   if(tempo.lt.10.d0)then
     write(step_str,'(f7.5)')tempo
   elseif(tempo.ge.10.d0.and.tempo.lt.100.d0)then
     write(step_str,'(f7.4)')tempo
   elseif(tempo.ge.100.d0.and.tempo.lt.1000.d0)then
     write(step_str,'(f7.3)')tempo
   else
     write(step_str,'(f7.2)')tempo
   endif
   write(1,*)'    <DataSet timestep="'//trim(adjustl(step_str))//'" file="Solution_vtu/Solution.'//trim(file_str)//'.vtu"/>'
   write(1,*)'  </Collection>'
   write(1,*)'</VTKFile>'
 endif
 close(1)

100 format('<?xml version="1.0"?>')

 end subroutine file_pvd

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Output_lgrid(it,tempo,x_lg,y_lg,OUT_TYPE,nodi,elementi,connessioni,dim_x_lg,dim_y_lg,em_lg,nt,OUT_FILE_nb)

 Implicit none

 logical :: inside(elementi)
 character(len=100) :: filename,line(2+nt)
 integer :: i,j,name,elem_g
 double precision :: dist,dist_max
 logical, intent(in) :: OUT_TYPE
 integer, intent(in) :: it,nodi,elementi,connessioni(elementi,4),em_lg(nodi),nt,OUT_FILE_nb
 double precision, intent(in) :: x_lg(nodi),y_lg(nodi),tempo,dim_x_lg,dim_y_lg

 inside=.true.

 if(OUT_TYPE)name=nt-1
 if(.not.OUT_TYPE.and.(it-1).eq.nt)name=nt-OUT_FILE_nb

 do i=1,elementi
   do j=1,nodi_elem
     if(em_lg(connessioni(i,j)).eq.0)then
     endif
     if(j.eq.1)dist=dsqrt((x_lg(connessioni(i,j))-x_lg(connessioni(i,3)))**2+(y_lg(connessioni(i,j))-y_lg(connessioni(i,3)))**2)
     if(j.eq.2)dist=dsqrt((x_lg(connessioni(i,j))-x_lg(connessioni(i,4)))**2+(y_lg(connessioni(i,j))-y_lg(connessioni(i,4)))**2)
     if(j.eq.3)dist=dsqrt((x_lg(connessioni(i,j))-x_lg(connessioni(i,1)))**2+(y_lg(connessioni(i,j))-y_lg(connessioni(i,1)))**2)
     if(j.eq.4)dist=dsqrt((x_lg(connessioni(i,j))-x_lg(connessioni(i,2)))**2+(y_lg(connessioni(i,j))-y_lg(connessioni(i,2)))**2)
     dist_max=10.d0*dsqrt(dim_x_lg**2+dim_y_lg**2)
     if(dist.gt.dist_max)then
       inside(i)=.false.
     endif
   enddo
 enddo
 elem_g=COUNT(inside)

 write(filename,'("/vtu_files/Grid/Grid.",I5.5,".vtu")')name
 open(unit=1,file=TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'//TRIM(OUT_PHASE)//filename,status='unknown',form='formatted')
 rewind(1)

 write(1,104) tempo
 write(1,*) '<UnstructuredGrid>'
 write(1,*) '<Piece NumberOfPoints="',elem_g*nodi_elem,'" NumberOfCells="',elem_g,'">'

 write(1,*) '<Points>'
 write(1,*) '<DataArray type="Float64" NumberOfComponents="3" Format="ascii">'
 do i=1,elementi
   do j=1,nodi_elem
     if(inside(i))write(1,*) x_lg(connessioni(i,j)),y_lg(connessioni(i,j)),0.0
   enddo
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '</Points>'

 write(1,*) '<Cells>'
 write(1,*) '<DataArray type="Int32" Name="connectivity" Format="ascii">'
 do i=1,elem_g
   write(1,*) (i-1)*4,(i-1)*4+1,(i-1)*4+2,(i-1)*4+3
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Int32" Name="offsets" Format="ascii">'
 do i=1,elem_g
   write(1,*) i*4
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '<DataArray type="Int32" Name="types" Format="ascii">'
 do i=1,elem_g
   write(1,*) 9
 enddo
 write(1,*) '</DataArray>'
 write(1,*) '</Cells>'
 write(1,*) '</Piece>'
 write(1,*) '</UnstructuredGrid>'
 write(1,*) '</VTKFile>'
 close(1)

 if(it.eq.1)then
    open(unit=1,file=TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'//TRIM(OUT_PHASE)//'/vtu_files/Grid.pvd',status='replace')
    write(1,106)
    write(1,*) '<VTKFile type="Collection" version="0.1" ByteOrder="LittleEndian">'
    write(1,*) '  <Collection>'
    if(tempo.lt.10.d0)then
      write(1,112) tempo,name
    elseif(tempo.ge.10.d0.and.tempo.lt.100.d0)then
      write(1,113) tempo,name
    elseif(tempo.ge.100.d0.and.tempo.lt.1000.d0)then
      write(1,114) tempo,name
    endif
    write(1,*) '  </Collection>'
    write(1,*) '</VTKFile>'
    close(1)
 else
   open(unit=1,file=TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'//TRIM(OUT_PHASE)//'/vtu_files/Grid.pvd',status='old')
   do i=1,2+nt
     read(1,'(A)')line(i)
   enddo
   close(1)
   open(unit=1,file=TRIM(OUT_DIR)//'/'//TRIM(OUT_MODEL)//'/'//TRIM(OUT_PHASE)//'/vtu_files/Grid.pvd',status='replace')
   do i=1,2+nt
     write(1,'(A)')TRIM(line(i))
   enddo
   if(tempo.lt.10.d0)then
     write(1,112) tempo,name
   elseif(tempo.ge.10.d0.and.tempo.lt.100.d0)then
     write(1,113) tempo,name
   elseif(tempo.ge.100.d0.and.tempo.lt.1000.d0)then
     write(1,114) tempo,name
   endif
   write(1,*) '  </Collection>'
   write(1,*) '</VTKFile>'
 endif
 close(1)
 close(2)

104 format('<VTKFile type="UnstructuredGrid" version="0.1" byte_order="BigEndian" time_myr="',f11.6,'">')
106 format('<?xml version="1.0"?>')
112 format('    <DataSet timestep="',f5.3,'" group="" part="0" file="Grid/Grid.',I5.5,'.vtu"/>')
113 format('    <DataSet timestep="',f6.3,'" group="" part="0" file="Grid/Grid.',I5.5,'.vtu"/>')
114 format('    <DataSet timestep="',f7.3,'" group="" part="0" file="Grid/Grid.',I5.5,'.vtu"/>')

 endsubroutine Output_lgrid

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Strain(dt,VV,marcatori,healing,healing_rate,thermal_act,T_heal,L_marc,F_v,F_p,theta_r_v,theta_r_p,eps1_v,eps2_v,&
 eps1_p,eps2_p,theta_visc,theta_plast,eps_v,eps_p,ndof,e2t_ist,spin,theta)

 Implicit none

 integer :: i
 double precision :: heal,I_marc(ndof,ndof),F_inc(ndof,ndof),C_v(ndof,ndof),C_p(ndof,ndof),lambda_c1_v,lambda_c2_v,lambda_c1_p,&
 lambda_c2_p,Ic_v,Ic_p,IIc_v,IIc_p,Iu_v,Iu_p,IIu_v,IIu_p,U_v(ndof,ndof),U_p(ndof,ndof),R_v(ndof,ndof),R_p(ndof,ndof),&
 V_v(ndof,ndof),V_p(ndof,ndof),detF_v,detF_p
 logical, intent(in) :: healing
 integer, intent(in) :: marcatori,VV(marcatori),ndof
 double precision, intent(in) :: dt,healing_rate,thermal_act,T_heal(marcatori),L_marc(marcatori,ndof,ndof),e2t_ist(marcatori),&
 spin(marcatori),theta(marcatori)
 double precision, intent(out) :: theta_r_v(marcatori),theta_r_p(marcatori),eps1_v(marcatori),eps2_v(marcatori),eps1_p(marcatori),&
 eps2_p(marcatori),theta_visc(marcatori),theta_plast(marcatori)
 double precision, intent(inout) :: F_v(marcatori,ndof,ndof),F_p(marcatori,ndof,ndof),eps_v(marcatori),eps_p(marcatori)

 I_marc=0.d0; I_marc(1,1)=1.d0; I_marc(2,2)=1.d0
 do i=1,marcatori
   if(healing)then
     heal=healing_rate*DEXP((-thermal_act/2.D0)*((1.D0/(T_heal(i)+1.D0))-0.5D0))
   else
     heal=0.d0
   endif
   F_inc=I_marc+L_marc(i,:,:)*dt
   if(VV(i).eq.2.or.VV(i).eq.3.or.VV(i).eq.4)then
     F_v(i,:,:)=matmul(F_inc,F_v(i,:,:))
     eps_v(i)=eps_v(i)+e2t_ist(i)*dt
   else
     F_p(i,:,:)=matmul(F_inc,F_p(i,:,:))
     eps_p(i)=eps_p(i)+e2t_ist(i)*dt
   endif

   C_v=matmul(transpose(F_v(i,:,:)),F_v(i,:,:))
   C_p=matmul(transpose(F_p(i,:,:)),F_p(i,:,:))
   lambda_c1_v=0.5d0*(C_v(1,1)+C_v(2,2))+dsqrt(0.25d0*(C_v(1,1)-C_v(2,2))**2+C_v(1,2)**2)
   detF_v=F_v(i,1,1)*F_v(i,2,2)-F_v(i,1,2)*F_v(i,2,1); lambda_c2_v=max(detF_v**2/max(lambda_c1_v,1.d-300),1.d-300)
   lambda_c1_p=0.5d0*(C_p(1,1)+C_p(2,2))+dsqrt(0.25d0*(C_p(1,1)-C_p(2,2))**2+C_p(1,2)**2)
   detF_p=F_p(i,1,1)*F_p(i,2,2)-F_p(i,1,2)*F_p(i,2,1); lambda_c2_p=max(detF_p**2/max(lambda_c1_p,1.d-300),1.d-300)

   Ic_v=lambda_c1_v+lambda_c2_v; Ic_p=lambda_c1_p+lambda_c2_p
   IIc_v=lambda_c1_v*lambda_c2_v; IIc_p=lambda_c1_p*lambda_c2_p
   Iu_v=dsqrt(Ic_v+2.d0*dsqrt(IIc_v)); Iu_p=dsqrt(Ic_p+2.d0*dsqrt(IIc_p))
   IIu_v=dsqrt(IIc_v); IIu_p=dsqrt(IIc_p)
   U_v=-Iu_v*((C_v-(IIu_v+Ic_v)*I_marc)/(IIu_v*(IIu_v+Ic_v)+IIc_v))
   U_p=-Iu_p*((C_p-(IIu_p+Ic_p)*I_marc)/(IIu_p*(IIu_p+Ic_p)+IIc_p))
   R_v=matmul(F_v(i,:,:),U_v)
   R_p=matmul(F_p(i,:,:),U_p)
   V_v=matmul(F_v(i,:,:),transpose(R_v))
   V_p=matmul(F_p(i,:,:),transpose(R_p))
   theta_r_v(i)=atan2(R_v(2,1),R_v(1,1))*180.D0/ACOS(-1.D0)
   theta_r_p(i)=atan2(R_p(2,1),R_p(1,1))*180.D0/ACOS(-1.D0)
   theta_visc(i)=(0.5d0*atan2(2.d0*V_v(1,2),V_v(1,1)-V_v(2,2)))*180.D0/ACOS(-1.D0)
   theta_plast(i)=(0.5d0*atan2(2.d0*V_p(1,2),V_p(1,1)-V_p(2,2)))*180.D0/ACOS(-1.D0)
   eps1_v(i)=0.5d0*log(lambda_c1_v); eps2_v(i)=0.5d0*log(lambda_c2_v)
   eps1_p(i)=0.5d0*log(lambda_c1_p); eps2_p(i)=0.5d0*log(lambda_c2_p)

   eps_v(i)=eps_v(i)*(1.d0-heal*dt); eps_p(i)=eps_p(i)*(1.d0-heal*dt)
   if(eps_p(i).gt.e1)eps_p(i)=e1
   if(eps_v(i).gt.e1v)eps_v(i)=e1v
   if(eps_v(i).lt.0.d0)eps_v(i)=0.d0; if(eps_p(i).lt.0.d0)eps_p(i)=0.d0

   if(n_marc(i).eq.126250)write(666,'(f8.5,f6.1,(5x,10f15.7))')it*dt/t0,theta_plast(i),eps1_p(i),eps2_p(i),R_p(1,1),R_p(1,2),&
      R_p(2,1),R_p(2,2),V_p(1,1),V_p(1,2),V_p(2,1),V_p(2,2)
 enddo

 end subroutine Strain

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Upper_Boundary(x,y,nodi,nodi_x,nodi_y,Vx,Vy,dt,delta_x,delta_y,connessioni,nodi_elem,elementi,chain,x_chain,y_chain,&
 elem_x,elem_y,larghezza,altezza,h0,v0,eps,free_surface,erosione,aria,xmin_elem,ymin_elem,esp_m,esp_n,kappa_f,kappa_d,x_min,x_max,&
 y_min,y_max,g_coeff,gsed_coeff,p_coeff,sealevel,poro_s,poro_sh,zporo_s,zporo_sh,ratio,L_coeff,kappa_s,kappa_sh,kappa_fsed,&
 kappa_dsed,layer_x,layer_y,n_elem_x,n_elem_y,thick_x,thick_y,sed_layer,element_type,air_layer,x_elem,y_elem)

 Implicit none
 
 integer :: i,j,k,colonna,riga
 double precision :: vx_chain(chain),vy_chain(chain),x_chain_temp(chain),y_chain_temp(chain),xc,yc,N(nodi_elem),x_temp(nodi_x),&
 y_temp(nodi_x),y0(nodi_x),y_up_tmp(nodi_x),y_uplift(nodi_x),dy,dy_sed(nodi_x)

 logical, intent(in) :: erosione,free_surface,air_layer
 integer, intent(in) :: nodi,nodi_x,nodi_y,elementi,nodi_elem,connessioni(elementi,nodi_elem),chain,elem_x,elem_y,&
 layer_x,layer_y,n_elem_x(layer_x),n_elem_y(layer_y),element_type
 
 double precision, intent(in) :: x(nodi),Vx(nodi),Vy(nodi),dt,larghezza,altezza,delta_x(elementi),eps,h0,v0,aria,&
 xmin_elem(elementi),ymin_elem(elementi),esp_m,esp_n,kappa_f,kappa_d,x_min,x_max,y_min,y_max,g_coeff,gsed_coeff,p_coeff,sealevel,&
 poro_s,poro_sh,zporo_s,zporo_sh,ratio,L_coeff,kappa_s,kappa_sh,kappa_fsed,kappa_dsed,thick_x(layer_x),thick_y(layer_y)

 logical, intent(out) :: sed_layer(elem_x)
 double precision, intent(inout) :: x_chain(chain),y_chain(chain),y(nodi),delta_y(elementi),x_elem(elementi),y_elem(elementi)

 sed_layer=.false.
 if(free_surface)then
   do i=nodi_x*(nodi_y-1)+1,nodi
     y_up_tmp(i-nodi_x*(nodi_y-1))=y(i)+Vy(i)*dt
     if(.not.erosione.or.equilib)y_temp(i-nodi_x*(nodi_y-1))=y_up_tmp(i-nodi_x*(nodi_y-1))
     x_temp(i-nodi_x*(nodi_y-1))=x(i)+Vx(i)*dt
     y0(i-nodi_x*(nodi_y-1))=y(i)
   enddo
   if(erosione.and..not.equilib)call Erosion(nodi_x,3,h0,larghezza*h0,2.d03,dt*t0/(365.d0*24.d0*3600.d0),x_temp*h0,&
                                     y(nodi_x*(nodi_y-1)+1:nodi)*h0,Vy(nodi_x*(nodi_y-1)+1:nodi)*v0*365.d0*24.d0*3600.d0,kappa_d,&
                                     kappa_f,g_coeff,gsed_coeff,p_coeff,sealevel,poro_s,poro_sh,zporo_s,zporo_sh,ratio,L_coeff,&
                                     kappa_s,kappa_sh,esp_m,esp_n,kappa_fsed,kappa_dsed,y_temp)
   do i=2,nodi_x-1
     if(x_temp(i).ge.x(i+nodi_x*(nodi_y-1)))then
       y(i+nodi_x*(nodi_y-1))=(y_temp(i)-y_temp(i-1))*((x(i+nodi_x*(nodi_y-1))-x_temp(i-1))/(x_temp(i)-x_temp(i-1)))+y_temp(i-1)
       y_uplift(i)=(y_up_tmp(i)-y_up_tmp(i-1))*((x(i+nodi_x*(nodi_y-1))-x_temp(i-1))/(x_temp(i)-x_temp(i-1)))+y_up_tmp(i-1)
     elseif(x_temp(i).lt.x(i+nodi_x*(nodi_y-1)))then
       y(i+nodi_x*(nodi_y-1))=(y_temp(i+1)-y_temp(i))*((x(i+nodi_x*(nodi_y-1))-x_temp(i))/(x_temp(i+1)-x_temp(i)))+y_temp(i)
       y_uplift(i)=(y_up_tmp(i+1)-y_up_tmp(i))*((x(i+nodi_x*(nodi_y-1))-x_temp(i))/(x_temp(i+1)-x_temp(i)))+y_up_tmp(i)
     endif
   enddo
   y(nodi_x*(nodi_y-1)+1)=y_temp(1)
   y_uplift(1)=y_temp(1)
   y(nodi)=y_temp(nodi_x)
   y_uplift(nodi_x)=y_temp(nodi_x)
   do i=1,nodi_x
     dy=y(i+nodi_x*(nodi_y-1))-y0(i)
     dy_sed(i)=y(i+nodi_x*(nodi_y-1))-y_uplift(i)
     do j=2,nodi_y-1
       y(nodi_x*(j-1)+i)=y(nodi_x*(j-1)+i)+dy*((y(nodi_x*(j-1)+i)-y(i))/(y(nodi_x*(nodi_y-1)+i)-y(i)))
     enddo
   enddo
   x_elem=0.d0
   y_elem=0.d0
   N=0.25D0
   do j=1,elem_y
     do i=1,elem_x
       if(j.eq.elem_y.and.(dy_sed(i)+dy_sed(i+1))/2.d0.gt.0.d0)sed_layer(i)=.true.
       indice=elem_x*(j-1)+i
       delta_y(indice)=dabs((y(connessioni(indice,4))-y(connessioni(indice,1)))+(y(connessioni(indice,3))-&
                       y(connessioni(indice,2))))/2.d0
       do k=1,nodi_elem
         x_elem(indice)=x_elem(indice)+x(connessioni(indice,k))*N(k)
         y_elem(indice)=y_elem(indice)+y(connessioni(indice,k))*N(k)
       enddo
     enddo
   enddo
 elseif(air_layer)then
   vx_chain=0.d0
   vy_chain=0.d0
   do i=1,chain
     call Composizione(elementi,nodi,nodi_elem,connessioni,x,y,elem_x,elem_y,x_chain(i),y_chain(i),j,x_min,x_max,&
          y_min,y_max,larghezza,altezza,free_surface,colonna,riga,layer_x,layer_y,n_elem_x,n_elem_y,thick_x,thick_y,depth(i))
     xc=(2.d0/delta_x(j))*(x_chain(i)-xmin_elem(j))-1.d0
     yc=(2.d0/delta_y(j))*(y_chain(i)-ymin_elem(j))-1.d0
     N=(/0.25D0*(1.d0-xc)*(1.d0-yc),0.25D0*(1.d0+xc)*(1.d0-yc),&
         0.25D0*(1.d0+xc)*(1.d0+yc),0.25D0*(1.d0-xc)*(1.d0+yc)/)
     do k=1,nodi_elem
       vx_chain(i)=vx_chain(i)+Vx(connessioni(j,k))*N(k)
       vy_chain(i)=vy_chain(i)+Vy(connessioni(j,k))*N(k)
     enddo
     if(x_chain(i).le.(10.d0*delta_x(1)).or.x_chain(i).ge.larghezza-(10.d0*delta_x(elem_x)))vy_chain(i)=0.d0
     if(.not.erosione)y_chain_temp(i)=y_chain(i)+vy_chain(i)*dt
     x_chain_temp(i)=x_chain(i)+vx_chain(i)*dt
     if(x_chain_temp(i).le.x_chain_temp(i-1))x_chain_temp(i)=x_chain_temp(i-1)+eps
   enddo
   if(erosione)call Erosion(chain,3,h0,larghezza*h0,2.d03,dt*t0/(365.d0*24.d0*3600.d0),x_chain*h0,y_chain,vy_chain*v0*365.d0*&
                    24.d0*3600.d0,kappa_d,kappa_f,g_coeff,gsed_coeff,p_coeff,sealevel,poro_s,poro_sh,zporo_s,zporo_sh,ratio,&
                    L_coeff,kappa_s,kappa_sh,esp_m,esp_n,kappa_fsed,kappa_dsed,y_chain_temp)
   do i=1,chain
     if(x_chain(i).lt.x_chain_temp(1))then
       y_chain(i)=(y_chain_temp(2)-y_chain_temp(1))*((x_chain(i)-x_chain_temp(1))/(x_chain_temp(2)-&
                  x_chain_temp(1)))+y_chain_temp(1)
     elseif(x_chain(i).ge.x_chain_temp(chain))then
       y_chain(i)=(y_chain_temp(chain)-y_chain_temp(chain-1))*((x_chain(i)-x_chain_temp(chain-1))/(x_chain_temp(chain)-&
                  x_chain_temp(chain-1)))+y_chain_temp(chain-1)
     else
       do j=1,chain-1
         if(x_chain(i).ge.x_chain_temp(j).and.x_chain(i).lt.x_chain_temp(j+1))then
           y_chain(i)=(y_chain_temp(j+1)-y_chain_temp(j))*((x_chain(i)-x_chain_temp(j))/(x_chain_temp(j+1)-&
                      x_chain_temp(j)))+y_chain_temp(j)
           exit
         endif
       enddo
     endif
   enddo
 endif

 end subroutine Upper_Boundary

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Erosion(nx,ny,h0,xl,yl,dt,xt,ht,ut,kappa_d,kappa_f,g_coeff,gsed_coeff,p_coeff,sealevel,poro_s,poro_sh,zporo_s,zporo_sh,&
 ratio,L_coeff,kappa_s,kappa_sh,esp_m,esp_n,kfsed,kdsed,h_out)

 Implicit none

 double precision, parameter :: dtmax=2.5D03
 integer :: istep,nstep
 double precision :: dt0,x(nx*ny),y(nx*ny),h(nx*ny),u(nx*ny),kf(nx*ny),kd(nx*ny)
 integer, intent(in) :: nx,ny
 double precision, intent(in) :: h0,xl,yl,dt,xt(nx),ht(nx),ut(nx),kfsed,esp_m,esp_n,kdsed,g_coeff,gsed_coeff,p_coeff,sealevel,&
 poro_s,poro_sh,zporo_s,zporo_sh,ratio,L_coeff,kappa_s,kappa_sh,kappa_d,kappa_f

 double precision, intent(out) :: h_out(nx)

 nstep=INT(dt/dtmax)
 dt0=dt/(nstep+1)

 x(1:nx)=xt
 x(nx+1:nx*(ny-1))=xt
 x(nx*(ny-1)+1:nx*ny)=xt
 y(1:nx)=-1.d03
 y(nx+1:nx*(ny-1))=0.d03
 y(nx*(ny-1)+1:nx*ny)=1.d03
 h(1:nx)=ht
 h(nx+1:nx*(ny-1))=ht
 h(nx*(ny-1)+1:nx*ny)=ht
 u(1:nx)=ut
 u(nx+1:nx*(ny-1))=ut
 u(nx*(ny-1)+1:nx*ny)=ut
 kf=kappa_f
 kd=kappa_d

 call FastScape_Init()

 call FastScape_Set_NX_NY(nx,ny)
 call FastScape_Setup()
 call FastScape_Set_XL_YL(xl,yl)
 call FastScape_Set_DT(dt0)

 call FastScape_Init_H(h)
 call FastScape_Set_Erosional_Parameters(kf,kfsed,esp_m,esp_n,kd,kdsed,g_coeff,gsed_coeff,p_coeff)
 call FastScape_Set_Marine_Parameters(sealevel,poro_s,poro_sh,zporo_s,zporo_sh,ratio,L_coeff,kappa_s,kappa_sh)
 call FastScape_Set_U(u)
 call FastScape_Set_BC(1111)

 call FastScape_Get_Step(istep)

 do while (istep.lt.nstep+1)
   call FastScape_Execute_Step()
   call FastScape_Get_Step(istep)
   call FastScape_Copy_h(h)
 enddo
 h_out=h(nx+1:nx*(ny-1))/h0

! call FastScape_Debug()
 call FastScape_Destroy()

 end subroutine Erosion

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Advezione(elementi,elem_x,elem_y,nodi,nodi_elem,x,y,x_marc,y_marc,n_marc,marcatori,marcatoritot,elem_marc,Vx,Vy,&
 connessioni,dt,C,nmax,larghezza,altezza,x_min,x_max,y_min,y_max,ndime,vel_corr,runge,layer_x,layer_y,n_elem_x,n_elem_y,thick_x,&
 thick_y,inside,marc_in,marc_in_elem,marc_agg,type_marc,W_b,W_f,W_m,melt_fraction,free_surface,erosione,chain,x_chain,y_chain,&
 t_air,t_sed,n_marc_tmp,type_marc_tmp,elem_marc_tmp,x_marc_tmp,y_marc_tmp,W_b_tmp,W_f_tmp,W_m_tmp,melt_fraction_tmp,colonna_marc,&
 colonna_marc_tmp,depth,depth_tmp,F_v,F_p,eps_v,eps_p,F_v_tmp,F_p_tmp,epsv_tmp,epsp_tmp,ndof,Lmarc,Lmarc_tmp,VV,VV_tmp)

 Implicit none

 integer :: i,colonna,riga,col_chain
 double precision :: ymin
 logical, intent(in) :: vel_corr,runge,free_surface,erosione
 integer, intent(in) :: elementi,nodi_elem,nodi,connessioni(elementi,nodi_elem),elem_x,elem_y,ndime,layer_x,layer_y,ndof,&
 n_elem_x(layer_x),n_elem_y(layer_y),marcatori,marcatoritot,n_marc(marcatori),nmax(elementi),chain,t_air,t_sed,VV(marcatori)

 double precision, intent(in) :: Vx(nodi),Vy(nodi),dt,x(nodi),y(nodi),larghezza,altezza,x_min,x_max,y_min,y_max,thick_x(layer_x),&
 thick_y(layer_y),W_b(marcatori),W_f(marcatori),W_m(marcatori),melt_fraction(marcatori),x_chain(chain),y_chain(chain),&
 F_v(marcatori,ndof,ndof),F_p(marcatori,ndof,ndof),eps_v(marcatori),eps_p(marcatori),Lmarc(marcatori,ndof,ndof)

 logical, intent(out) :: inside(marcatori)
 integer, intent(out) :: C(elementi),marc_in,marc_agg,marc_in_elem(elementi,maxval(nmax*2)),n_marc_tmp(marcatori),elem_marc_tmp&
 (marcatoritot),type_marc_tmp(marcatori),colonna_marc_tmp(marcatoritot),VV_tmp(marcatori)

 double precision, intent(out) :: x_marc_tmp(marcatori),y_marc_tmp(marcatori),W_b_tmp(marcatori),W_f_tmp(marcatori),&
 W_m_tmp(marcatori),melt_fraction_tmp(marcatori),depth(marcatori),depth_tmp(marcatori),F_v_tmp(marcatori,ndof,ndof),&
 F_p_tmp(marcatori,ndof,ndof),epsv_tmp(marcatori),epsp_tmp(marcatori),Lmarc_tmp(marcatori,ndof,ndof)

 integer, intent(inout) :: elem_marc(marcatoritot),type_marc(marcatori),colonna_marc(marcatoritot)
 double precision, intent(inout) :: x_marc(marcatori),y_marc(marcatori)

 C=0
 marc_in=0; marc_agg=0; marc_in_elem=0
 inside=.false.
 do i=1,marcatori
   if(runge)then
     call Runge_4th(x_marc(i),y_marc(i),elem_marc(n_marc(i)),ndime,elementi,nodi_elem,connessioni,x,y,nodi,vel_corr,Vx,Vy,dt,&
          elem_x,elem_y,x_min,x_max,y_min,y_max,larghezza,altezza,free_surface,layer_x,layer_y,n_elem_x,n_elem_y,thick_x,thick_y)
   else
     call Runge_2nd(x_marc(i),y_marc(i),elem_marc(n_marc(i)),ndime,elementi,nodi_elem,connessioni,x,y,nodi,vel_corr,Vx,Vy,dt,&
          elem_x,elem_y,x_min,x_max,y_min,y_max,larghezza,altezza,free_surface,layer_x,layer_y,n_elem_x,n_elem_y,thick_x,thick_y)
   endif
   if(.not.free_surface.and.erosione)then
     col_chain=INT((x_marc(i)/larghezza)*(chain-1))+1
     if(col_chain.gt.chain-1)col_chain=chain-1
     ymin=(y_chain(col_chain+1)-y_chain(col_chain))*((x_marc(i)-x_chain(col_chain))/(x_chain(col_chain+1)-&
          x_chain(col_chain)))+y_chain(col_chain)
     if(type_marc(i).eq.t_air.and.y_marc(i).lt.ymin)type_marc(i)=t_sed
     if(type_marc(i).ne.t_air.and.y_marc(i).gt.ymin)type_marc(i)=t_air
   endif
   call Composizione(elementi,nodi,nodi_elem,connessioni,x,y,elem_x,elem_y,x_marc(i),y_marc(i),elem_marc(n_marc(i)),x_min,x_max,&
        y_min,y_max,larghezza,altezza,free_surface,colonna_marc(n_marc(i)),riga,layer_x,layer_y,n_elem_x,n_elem_y,thick_x,thick_y,&
        depth(i))
   if(elem_marc(n_marc(i)).ne.0)then
     C(elem_marc(n_marc(i)))=C(elem_marc(n_marc(i)))+1
     marc_in=marc_in+1
     inside(i)=.true.
     if(check_markers)marc_in_elem(elem_marc(n_marc(i)),C(elem_marc(n_marc(i))))=i
   endif
   n_marc_tmp(i)=n_marc(i)
   type_marc_tmp(i)=type_marc(i)
   elem_marc_tmp(i)=elem_marc(n_marc(i))
   colonna_marc_tmp(i)=colonna_marc(n_marc(i))
   x_marc_tmp(i)=x_marc(i); y_marc_tmp(i)=y_marc(i)
   F_v_tmp(i,:,:)=F_v(i,:,:); F_p_tmp(i,:,:)=F_p(i,:,:); Lmarc_tmp(i,:,:)=Lmarc(i,:,:)
   epsv_tmp(i)=eps_v(i); epsp_tmp(i)=eps_p(i)
   VV_tmp(i)=VV(i)
   W_b_tmp(i)=W_b(i); W_f_tmp(i)=W_f(i); W_m_tmp(i)=W_m(i)
   melt_fraction_tmp(i)=melt_fraction(i)
   depth_tmp(i)=depth(i)
 enddo

 end subroutine Advezione

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 Subroutine Runge_4th(x_marc,y_marc,elem_marc,ndime,elementi,nodi_elem,connessioni,x,y,nodi,vel_corr,Vx,Vy,dt,elem_x,elem_y,&
 x_min,x_max,y_min,y_max,larghezza,altezza,free_surface,layer_x,layer_y,n_elem_x,n_elem_y,thick_x,thick_y)

 Implicit none

 integer :: i,j,e_m,colonna,riga
 double precision :: vx_rg(4),vy_rg(4),x_m,y_m,posgp(ndime),corr_u,corr_v,N(nodi_elem),vx_marc,vy_marc
 logical, intent(in) :: vel_corr,free_surface
 integer, intent(in) :: elem_marc,ndime,elementi,nodi_elem,nodi,connessioni(elementi,nodi_elem),elem_x,elem_y,layer_x,layer_y,&
 n_elem_x(layer_x),n_elem_y(layer_y)
 double precision, intent(in) :: x(nodi),y(nodi),Vx(nodi),Vy(nodi),dt,x_min,x_max,y_min,y_max,larghezza,altezza,thick_x(layer_x),&
 thick_y(layer_y)
 double precision, intent(inout) :: x_marc,y_marc

 vx_rg=0.d0; vy_rg=0.d0
 x_m=x_marc; y_m=y_marc; e_m=elem_marc
 do i=1,4
   posgp(1)=(2.d0/delta_x(e_m))*(x_m-xmin_elem(e_m))-1.d0
   posgp(2)=(4*y_m-((1.d0-posgp(1))*y(connessioni(e_m,1))+(1.d0+posgp(1))*y(connessioni(e_m,2))+&
          (1.d0+posgp(1))*y(connessioni(e_m,3))+(1.d0-posgp(1))*y(connessioni(e_m,4))))/&
          (-(1.d0-posgp(1))*y(connessioni(e_m,1))-(1.d0+posgp(1))*y(connessioni(e_m,2))+&
          (1.d0+posgp(1))*y(connessioni(e_m,3))+(1.d0-posgp(1))*y(connessioni(e_m,4)))
   if(posgp(1).lt.-1.d0.or.posgp(1).gt.1.d0.or.posgp(2).lt.-1.d0.or.posgp(2).gt.1.d0)then
     call Composizione(elementi,nodi,nodi_elem,connessioni,x,y,elem_x,elem_y,x_m,y_m,e_m,x_min,x_max,y_min,y_max,&
          larghezza,altezza,free_surface,colonna,riga,layer_x,layer_y,n_elem_x,n_elem_y,thick_x,thick_y,depth(i))
     posgp(1)=(2.d0/delta_x(e_m))*(x_m-xmin_elem(e_m))-1.d0
     posgp(2)=(4*y_m-((1.d0-posgp(1))*y(connessioni(e_m,1))+(1.d0+posgp(1))*y(connessioni(e_m,2))+&
              (1.d0+posgp(1))*y(connessioni(e_m,3))+(1.d0-posgp(1))*y(connessioni(e_m,4))))/&
              (-(1.d0-posgp(1))*y(connessioni(e_m,1))-(1.d0+posgp(1))*y(connessioni(e_m,2))+&
              (1.d0+posgp(1))*y(connessioni(e_m,3))+(1.d0-posgp(1))*y(connessioni(e_m,4)))
   endif
   N=(/0.25D0*(1.d0-posgp(1))*(1.d0-posgp(2)),0.25D0*(1.d0+posgp(1))*(1.d0-posgp(2)),&
       0.25D0*(1.d0+posgp(1))*(1.d0+posgp(2)),0.25D0*(1.d0-posgp(1))*(1.d0+posgp(2))/)
   corr_u=0.d0
   corr_v=0.d0
   if(vel_corr)call Correzione_Velocita(posgp,nodi_elem,ndime,x(connessioni(e_m,:)),y(connessioni(e_m,:)),&
                    Vx(connessioni(e_m,:)),Vy(connessioni(e_m,:)),corr_u,corr_v)
   do j=1,nodi_elem
     vx_rg(i)=vx_rg(i)+N(j)*Vx(connessioni(e_m,j))
     vy_rg(i)=vy_rg(i)+N(j)*Vy(connessioni(e_m,j))
   enddo
   vx_rg(i)=vx_rg(i)+corr_u
   vy_rg(i)=vy_rg(i)+corr_v
   if(i.eq.1.or.i.eq.2)then
     x_m=x_marc+vx_rg(i)*dt/2.d0
     y_m=y_marc+vy_rg(i)*dt/2.d0
   elseif(i.eq.3)then
     x_m=x_marc+vx_rg(i)*dt
     y_m=y_marc+vy_rg(i)*dt
   endif
 enddo
 vx_marc=1.d0/6.d0*(vx_rg(1)+2.d0*vx_rg(2)+2.d0*vx_rg(3)+vx_rg(4))
 vy_marc=1.d0/6.d0*(vy_rg(1)+2.d0*vy_rg(2)+2.d0*vy_rg(3)+vy_rg(4))
 x_marc=x_marc+vx_marc*dt
 y_marc=y_marc+vy_marc*dt

 end subroutine Runge_4th

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 Subroutine Runge_2nd(x_marc,y_marc,elem_marc,ndime,elementi,nodi_elem,connessioni,x,y,nodi,vel_corr,Vx,Vy,dt,elem_x,elem_y,&
 x_min,x_max,y_min,y_max,larghezza,altezza,free_surface,layer_x,layer_y,n_elem_x,n_elem_y,thick_x,thick_y)

 Implicit none

 integer :: i,j,e_m,colonna,riga
 double precision :: vx_rg(2),vy_rg(2),x_m,y_m,posgp(ndime),corr_u,corr_v,N(nodi_elem)
 logical, intent(in) :: vel_corr,free_surface
 integer, intent(in) :: elem_marc,ndime,elementi,nodi_elem,nodi,connessioni(elementi,nodi_elem),elem_x,elem_y,layer_x,layer_y,&
 n_elem_x(layer_x),n_elem_y(layer_y)
 double precision, intent(in) :: x(nodi),y(nodi),Vx(nodi),Vy(nodi),dt,x_min,x_max,y_min,y_max,larghezza,altezza,thick_x(layer_x),&
 thick_y(layer_y)
 double precision, intent(inout) :: x_marc,y_marc

 vx_rg=0.d0; vy_rg=0.d0
 x_m=x_marc; y_m=y_marc; e_m=elem_marc
 do i=1,2
  if(e_m.ne.0)posgp(1)=(2.d0/delta_x(e_m))*(x_m-xmin_elem(e_m))-1.d0
  if(e_m.ne.0)posgp(2)=(4*y_m-((1.d0-posgp(1))*y(connessioni(e_m,1))+(1.d0+posgp(1))*y(connessioni(e_m,2))+&
                       (1.d0+posgp(1))*y(connessioni(e_m,3))+(1.d0-posgp(1))*y(connessioni(e_m,4))))/&
                       (-(1.d0-posgp(1))*y(connessioni(e_m,1))-(1.d0+posgp(1))*y(connessioni(e_m,2))+&
                       (1.d0+posgp(1))*y(connessioni(e_m,3))+(1.d0-posgp(1))*y(connessioni(e_m,4)))
   if(posgp(1).lt.-1.d0.or.posgp(1).gt.1.d0.or.posgp(2).lt.-1.d0.or.posgp(2).gt.1.d0)then
     call Composizione(elementi,nodi,nodi_elem,connessioni,x,y,elem_x,elem_y,x_m,y_m,e_m,x_min,x_max,y_min,y_max,&
          larghezza,altezza,free_surface,colonna,riga,layer_x,layer_y,n_elem_x,n_elem_y,thick_x,thick_y,depth(i))
     if(e_m.ne.0)posgp(1)=(2.d0/delta_x(e_m))*(x_m-xmin_elem(e_m))-1.d0
     if(e_m.ne.0)posgp(2)=(4*y_m-((1.d0-posgp(1))*y(connessioni(e_m,1))+(1.d0+posgp(1))*y(connessioni(e_m,2))+&
                          (1.d0+posgp(1))*y(connessioni(e_m,3))+(1.d0-posgp(1))*y(connessioni(e_m,4))))/&
                          (-(1.d0-posgp(1))*y(connessioni(e_m,1))-(1.d0+posgp(1))*y(connessioni(e_m,2))+&
                          (1.d0+posgp(1))*y(connessioni(e_m,3))+(1.d0-posgp(1))*y(connessioni(e_m,4)))
   endif
   if(e_m.ne.0)then
     N=(/0.25D0*(1.d0-posgp(1))*(1.d0-posgp(2)),0.25D0*(1.d0+posgp(1))*(1.d0-posgp(2)),&
         0.25D0*(1.d0+posgp(1))*(1.d0+posgp(2)),0.25D0*(1.d0-posgp(1))*(1.d0+posgp(2))/)
     corr_u=0.d0
     corr_v=0.d0
     if(vel_corr)call Correzione_Velocita(posgp,nodi_elem,ndime,x(connessioni(e_m,:)),y(connessioni(e_m,:)),&
                      Vx(connessioni(e_m,:)),Vy(connessioni(e_m,:)),corr_u,corr_v)
     do j=1,nodi_elem
       vx_rg(i)=vx_rg(i)+N(j)*Vx(connessioni(e_m,j))
       vy_rg(i)=vy_rg(i)+N(j)*Vy(connessioni(e_m,j))
     enddo
     vx_rg(i)=vx_rg(i)+corr_u
     vy_rg(i)=vy_rg(i)+corr_v
     if(i.eq.1)then
       x_m=x_marc+vx_rg(i)*dt/2.d0
       y_m=y_marc+vy_rg(i)*dt/2.d0
     endif
   endif
 enddo
 if(e_m.ne.0)then
   x_marc=x_marc+vx_rg(2)*dt
   y_marc=y_marc+vy_rg(2)*dt
 endif

 end subroutine Runge_2nd

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 Subroutine Correzione_Velocita(posgp,nodi_elem,ndime,x_conn,y_conn,u_conn,v_conn,corr_u,corr_v)

 Implicit none

 double precision :: coord(ndime,nodi_elem),dNst(nodi_elem,ndime),jacob(ndime,ndime),u14,u23,u12,u34,v14,v23,v12,v34,corr_b,corr_d
 integer, intent(in) :: nodi_elem,ndime
 double precision, intent(in) :: x_conn(nodi_elem),y_conn(nodi_elem),posgp(ndime),u_conn(nodi_elem),v_conn(nodi_elem)
 double precision, intent(out) :: corr_u,corr_v

 dNst=RESHAPE((/-0.25D0*(1.d0-posgp(2)),0.25D0*(1.d0-posgp(2)),0.25D0*(1.d0+posgp(2)),&
      -0.25D0*(1.d0+posgp(2)),-0.25D0*(1.d0-posgp(1)),-0.25D0*(1.d0+posgp(1)),&
      0.25D0*(1.d0+posgp(1)),0.25D0*(1.d0-posgp(1))/),SHAPE=(/4,2/))
 coord(1,:)=x_conn(:)
 coord(2,:)=y_conn(:)
 jacob=matmul(coord,dNst)
 u14=0.25D0*(u_conn(1)-u_conn(4))
 u23=0.25D0*(u_conn(2)-u_conn(3))
 u12=0.25D0*(u_conn(1)-u_conn(2))
 u34=0.25D0*(u_conn(3)-u_conn(4))
 v14=0.25D0*(v_conn(1)-v_conn(4))
 v23=0.25D0*(v_conn(2)-v_conn(3))
 v12=0.25D0*(v_conn(1)-v_conn(2))
 v34=0.25D0*(v_conn(3)-v_conn(4))
 corr_b=(1.d0/(2.d0*jacob(1,1)))*(jacob(1,2)*(u14-u23)+jacob(2,2)*(v14-v23))
 corr_d=(1.d0/(2.d0*jacob(2,2)))*(jacob(1,1)*(u12+u34)+jacob(2,1)*(v12+v34))
 corr_u=corr_b*(1.d0-posgp(1))*(1.d0+posgp(1))
 corr_v=corr_d*(1.d0-posgp(2))*(1.d0+posgp(2))

 end subroutine Correzione_Velocita

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Add_remove_markers(free_surface,elementi,nmin,nmax,nodi,nodi_elem,connessioni,marc_in_elem,marcatori,marcatoritot,&
 n_marc,type_marc,delta_x,xmin_elem,ymin_elem,ymax_elem,x,y,x_marc,y_marc,larghezza,W_b,W_f,W_m,melt_fraction,C,n_marc_a,&
 type_marc_a,elem_marc_a,x_marc_a,y_marc_a,W_b_a,W_f_a,W_m_a,melt_fraction_a,marc_in,marc_agg,erosione,elem_x,elem_y,t_sed,equilib,&
 sed_layer,colonna_marc,colonna_marc_a,depth_a,F_v,F_p,epsv,epsp,F_v_a,F_p_a,epsv_a,epsp_a,ndof,Lmarc,Lmarc_a,VV,VV_a)

 Implicit none

 logical :: sed_mark
 integer :: i,j,ii,jj,k,kk,pos,in_elem,missed,plus,flag,em_h
 double precision :: dist,distmin,xx,yy,ymin,ymax,xmarc,ymarc,y_sed,dy,y_el
 logical, intent(in) :: free_surface,erosione,equilib,sed_layer(elem_x)
 integer, intent(in) :: elementi,ndof,nmin(elementi),nmax(elementi),nodi,nodi_elem,connessioni(elementi,nodi_elem),marc_in_elem&
 (elementi,maxval(nmax*2)),marcatori,marcatoritot,n_marc(marcatori),type_marc(marcatori),elem_x,elem_y,t_sed,colonna_marc&
 (marcatoritot),VV(marcatori)

 double precision :: distm(maxval(nmax)),xtmp(maxval(nmax)),ytmp(maxval(nmax))
 double precision, intent(in) :: delta_x(elementi),xmin_elem(elementi),ymin_elem(elementi),ymax_elem(elementi),x(nodi),y(nodi),&
 x_marc(marcatori),y_marc(marcatori),larghezza,W_b(marcatori),W_f(marcatori),W_m(marcatori),melt_fraction(marcatori),&
 F_v(marcatori,ndof,ndof),F_p(marcatori,ndof,ndof),epsv(marcatori),epsp(marcatori),Lmarc(marcatori,ndof,ndof)

 integer, intent(out) :: n_marc_a(SUM(nmin)),type_marc_a(SUM(nmin)),elem_marc_a(SUM(nmin)),colonna_marc_a(SUM(nmin)),VV_a(SUM(nmin))
 double precision, intent(out) :: x_marc_a(SUM(nmin)),y_marc_a(SUM(nmin)),W_b_a(SUM(nmin)),W_f_a(SUM(nmin)),W_m_a(SUM(nmin)),&
 melt_fraction_a(SUM(nmin)),depth_a(SUM(nmin)),F_v_a(SUM(nmin),ndof,ndof),F_p_a(SUM(nmin),ndof,ndof),epsv_a(SUM(nmin)),&
 epsp_a(SUM(nmin)),Lmarc_a(SUM(nmin),ndof,ndof)

 integer, intent(inout) :: C(elementi),marc_in,marc_agg

 do jj=1,elem_y
   do ii=1,elem_x 
     i=elem_x*(jj-1)+ii
     if(C(i).lt.nmin(i))then
       in_elem=C(i)
       missed=nmin(i)-C(i)
       y_sed=min(y(connessioni(i,4))-y(connessioni(i,1)),y(connessioni(i,3))-y(connessioni(i,2)))
       do k=1,in_elem
         if(type_marc(marc_in_elem(i,k)).ne.t_sed)then
           dy=((y(connessioni(i,3))-y(connessioni(i,4)))*((x_marc(marc_in_elem(i,k))-x(connessioni(i,4)))/(x(connessioni(i,3))-&
                x(connessioni(i,4))))+y(connessioni(i,4)))-y_marc(marc_in_elem(i,k))
         if(dy.le.y_sed)y_sed=dy
         endif
       enddo
       do j=1,missed
         marc_agg=marc_agg+1
         C(i)=C(i)+1
         sed_mark=.false.
         call random_number(xx)
         call random_number(yy)
         xmarc=xx*delta_x(i)+xmin_elem(i)
         if(free_surface)then
           ymax=(y(connessioni(i,3))-y(connessioni(i,4)))*((xmarc-x(connessioni(i,4)))/(x(connessioni(i,3))-&
                 x(connessioni(i,4))))+y(connessioni(i,4))
           ymin=(y(connessioni(i,2))-y(connessioni(i,1)))*((xmarc-x(connessioni(i,1)))/(x(connessioni(i,2))-&
                 x(connessioni(i,1))))+y(connessioni(i,1))
         else
           ymin=ymin_elem(i)
           ymax=ymax_elem(i)
         endif
         if(free_surface.and.erosione.and.sed_layer(ii).and.jj.eq.elem_y.and.ii.ne.1.and.ii.ne.elem_x.and.j.le.&
            CEILING(dble(missed)*y_sed/(ymax-ymin)))then
           ymarc=yy*y_sed+(ymax-y_sed)
           sed_mark=.true.
         else
           ymarc=yy*(ymax-ymin)+ymin
         endif
         distmin=larghezza
         do k=1,in_elem
           dist=dsqrt(((xmarc-x_marc(marc_in_elem(i,k)))**2)+((ymarc-y_marc(marc_in_elem(i,k)))**2))
           if(dist.lt.distmin)then
             distmin=dist
             pos=k
           endif
         enddo
         em_h=elem_x*(elem_y-1)+ii
         y_el=(y(connessioni(em_h,4))-y(connessioni(em_h,3)))*((xmarc-x(connessioni(em_h,3)))/(x(connessioni(em_h,4))-&
               x(connessioni(em_h,3))))+y(connessioni(em_h,3))
         n_marc_a(marc_agg)=marc_agg+marcatoritot
         x_marc_a(marc_agg)=xmarc; y_marc_a(marc_agg)=ymarc
         elem_marc_a(marc_agg)=i; colonna_marc_a(marc_agg)=ii
         Lmarc_a(marc_agg,:,:)=Lmarc(marc_in_elem(i,pos),:,:)
         F_v_a(marc_agg,:,:)=F_v(marc_in_elem(i,pos),:,:); F_p_a(marc_agg,:,:)=F_p(marc_in_elem(i,pos),:,:)
         epsv_a(marc_agg)=epsv(marc_in_elem(i,pos)); epsp_a(marc_agg)=epsp(marc_in_elem(i,pos))
         VV_a(marc_agg)=VV(marc_in_elem(i,pos))
         W_b_a(marc_agg)=W_b(marc_in_elem(i,pos)); W_m_a(marc_agg)=W_m(marc_in_elem(i,pos))
         W_f_a(marc_agg)=W_f(marc_in_elem(i,pos))
         melt_fraction_a(marc_agg)=melt_fraction(marc_in_elem(i,pos))
         depth_a(marc_agg)=y_el-ymarc
         if(sed_mark)then
           type_marc_a(marc_agg)=t_sed
         else
           type_marc_a(marc_agg)=type_marc(marc_in_elem(i,pos))
         endif
       enddo
     elseif(C(i).gt.nmax(i))then
       in_elem=C(i)
       plus=C(i)-nmax(i)
       do j=1,plus
         distmin=larghezza
         do k=1,in_elem
           if(inside(marc_in_elem(i,k)))then
             dist=0.d0
             do kk=1,in_elem
               if(k.ne.kk.and.inside(marc_in_elem(i,kk)))dist=dist+dsqrt(((x_marc(marc_in_elem(i,k))-x_marc(marc_in_elem(i,kk)))&
                  **2)+((y_marc(marc_in_elem(i,k))-y_marc(marc_in_elem(i,kk)))**2))
             enddo
             if(dist.lt.distmin)then
               distmin=dist
               flag=marc_in_elem(i,k)
             endif
           endif
         enddo
         inside(flag)=.false.
         C(i)=C(i)-1
         marc_in=marc_in-1
       enddo
     endif
   enddo
 enddo

 end subroutine Add_remove_markers

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Refine_markers(x_marc,y_marc,n_marc,marcatori,marcatoritot,elem_marc,type_marc,W_b,W_m,W_f,melt_fraction,inside,&
 marc_in,marc_agg,n_marc_a,type_marc_a,elem_marc_a,x_marc_a,y_marc_a,W_b_a,W_f_a,W_m_a,melt_fraction_a,n_marc_tmp,type_marc_tmp,&
 elem_marc_tmp,x_marc_tmp,y_marc_tmp,W_b_tmp,W_f_tmp,W_m_tmp,melt_fraction_tmp,colonna_marc,colonna_marc_a,colonna_marc_tmp,depth,&
 depth_tmp,depth_a,F_v,F_p,eps_v,eps_p,F_v_tmp,F_p_tmp,epsv_tmp,epsp_tmp,F_v_a,F_p_a,epsv_a,epsp_a,ndof,Lmarc,Lmarc_tmp,Lmarc_a,VV,&
 VV_tmp,VV_a)

 Implicit none

 integer :: i,j
 logical, intent(in) :: inside(marcatori)
 integer, intent(in) :: ndof,marc_in,marc_agg,n_marc_a(SUM(nmin)),type_marc_a(SUM(nmin)),elem_marc_a(SUM(nmin)),colonna_marc_a&
 (SUM(nmin)),n_marc_tmp(marcatori),type_marc_tmp(marcatori),elem_marc_tmp(marcatoritot),colonna_marc_tmp(marcatoritot),&
 VV_tmp(marcatori),VV_a(SUM(nmin))
 double precision, intent(in) :: x_marc_tmp(marcatori),y_marc_tmp(marcatori),W_b_tmp(marcatori),x_marc_a(SUM(nmin)),&
 y_marc_a(SUM(nmin)),W_b_a(SUM(nmin)),W_m_tmp(marcatori),W_m_a(SUM(nmin)),melt_fraction_tmp(marcatori),melt_fraction_a(SUM(nmin)),&
 W_f_tmp(marcatori),W_f_a(SUM(nmin)),depth_a(SUM(nmin)),depth_tmp(marcatori),F_v_tmp(marcatori,ndof,ndof),F_p_tmp(marcatori,ndof,&
 ndof),epsv_tmp(marcatori),epsp_tmp(marcatori),F_v_a(SUM(nmin),ndof,ndof),F_p_a(SUM(nmin),ndof,ndof),epsv_a(SUM(nmin)),&
 epsp_a(SUM(nmin)),Lmarc_tmp(marcatori,ndof,ndof),Lmarc_a(SUM(nmin),ndof,ndof)
 integer, intent(out) :: n_marc(marc_in+marc_agg),type_marc(marc_in+marc_agg),elem_marc(marcatoritot+marc_agg),&
 colonna_marc(marcatoritot+marc_agg),VV(marc_in+marc_agg)
 double precision, intent(out) :: x_marc(marc_in+marc_agg),y_marc(marc_in+marc_agg),W_b(marc_in+marc_agg),W_m(marc_in+marc_agg),&
 W_f(marc_in+marc_agg),melt_fraction(marc_in+marc_agg),depth(marc_in+marc_agg),F_v(marc_in+marc_agg,ndof,ndof),&
 F_p(marc_in+marc_agg,ndof,ndof),eps_v(marc_in+marc_agg),eps_p(marc_in+marc_agg),Lmarc(marc_in+marc_agg,ndof,ndof)

 integer, intent(inout) :: marcatori,marcatoritot

 j=0
 do i=1,marcatori
   if(inside(i))then
     j=j+1
     n_marc(j)=n_marc_tmp(i); type_marc(j)=type_marc_tmp(i)
     x_marc(j)=x_marc_tmp(i); y_marc(j)=y_marc_tmp(i)
     elem_marc(n_marc(j))=elem_marc_tmp(i); colonna_marc(n_marc(j))=colonna_marc_tmp(i)
     F_v(j,:,:)=F_v_tmp(i,:,:); F_p(j,:,:)=F_p_tmp(i,:,:); Lmarc(j,:,:)=Lmarc_tmp(i,:,:)
     eps_v(j)=epsv_tmp(i); eps_p(j)=epsp_tmp(i)
     VV(j)=VV_tmp(i)
     W_b(j)=W_b_tmp(i); W_m(j)=W_m_tmp(i); W_f(j)=W_f_tmp(i)
     melt_fraction(j)=melt_fraction_tmp(i)
     depth(j)=depth_tmp(i)
   endif
 enddo
 do i=1,marc_agg
   n_marc(i+marc_in)=n_marc_a(i); type_marc(i+marc_in)=type_marc_a(i)
   x_marc(i+marc_in)=x_marc_a(i); y_marc(i+marc_in)=y_marc_a(i)
   elem_marc(n_marc(i+marc_in))=elem_marc_a(i); colonna_marc(n_marc(i+marc_in))=colonna_marc_a(i)
   F_v(i+marc_in,:,:)=F_v_a(i,:,:); F_p(i+marc_in,:,:)=F_p_a(i,:,:); Lmarc(i+marc_in,:,:)=Lmarc_a(i,:,:)
   eps_v(i+marc_in)=epsv_a(i); eps_p(i+marc_in)=epsp_a(i)
   VV(i+marc_in)=VV_a(i)
   W_b(i+marc_in)=W_b_a(i); W_m(i+marc_in)=W_m_a(i); W_f(i+marc_in)=W_f_a(i)
   melt_fraction(i+marc_in)=melt_fraction_a(i)
   depth(i+marc_in)=depth_a(i)
 enddo 
 marcatori=marc_in+marc_agg
 marcatoritot=marcatoritot+marc_agg

 end subroutine Refine_markers

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 subroutine Advection_lgrid(free_surface,nodi_lg,elementi,nodi,nodi_elem,connessioni,elem_x,elem_y,layer_x,layer_y,n_elem_x,&
 n_elem_y,x,y,x_min,x_max,y_min,y_max,larghezza,altezza,thick_x,thick_y,Vx,Vy,dt,delta_x,xmin_elem,x_lg,y_lg,e_m,elem_lg,conn_lg,&
 eps,nodi_x_lg,nodi_y_lg,dim_y_lg)

 Implicit none

 integer :: i,j,k,kk,colonna,riga,vx_rg,vy_rg
 double precision :: posgp(2),N(nodi_elem)
 logical, intent(in) :: free_surface
 integer, intent(in) :: nodi_lg,elementi,nodi,nodi_elem,connessioni(elementi,nodi_elem),elem_x,elem_y,layer_x,layer_y,&
 n_elem_x(layer_x),n_elem_y(layer_y),elem_lg,conn_lg(elem_lg,4),nodi_x_lg,nodi_y_lg

 double precision, intent(in) :: x(nodi),y(nodi),x_min,x_max,y_min,y_max,larghezza,altezza,thick_x(layer_x),thick_y(layer_y),&
 Vx(nodi),Vy(nodi),dt,delta_x(elementi),xmin_elem(elementi),eps,dim_y_lg

 integer, intent(out) :: e_m(nodi_lg)
 double precision, intent(inout) :: x_lg(nodi_lg),y_lg(nodi_lg)

 do kk=1,nodi_y_lg
   do k=1,nodi_x_lg
     i=nodi_x_lg*(kk-1)+k
     vx_rg=0.d0
     vy_rg=0.d0
     call Composizione(elementi,nodi,nodi_elem,connessioni,x,y,elem_x,elem_y,x_lg(i),y_lg(i),e_m(i),x_min,x_max,y_min,y_max,&
          larghezza,altezza,free_surface,colonna,riga,layer_x,layer_y,n_elem_x,n_elem_y,thick_x,thick_y,depth(i))
     if(e_m(i).ne.0)then
       posgp(1)=(2.d0/delta_x(e_m(i)))*(x_lg(i)-xmin_elem(e_m(i)))-1.d0
       posgp(2)=(4*y_lg(i)-((1.d0-posgp(1))*y(connessioni(e_m(i),1))+(1.d0+posgp(1))*y(connessioni(e_m(i),2))+&
                (1.d0+posgp(1))*y(connessioni(e_m(i),3))+(1.d0-posgp(1))*y(connessioni(e_m(i),4))))/&
                (-(1.d0-posgp(1))*y(connessioni(e_m(i),1))-(1.d0+posgp(1))*y(connessioni(e_m(i),2))+&
                (1.d0+posgp(1))*y(connessioni(e_m(i),3))+(1.d0-posgp(1))*y(connessioni(e_m(i),4)))
       N=(/0.25D0*(1.d0-posgp(1))*(1.d0-posgp(2)),0.25D0*(1.d0+posgp(1))*(1.d0-posgp(2)),&
           0.25D0*(1.d0+posgp(1))*(1.d0+posgp(2)),0.25D0*(1.d0-posgp(1))*(1.d0+posgp(2))/)
       do j=1,nodi_elem
         vx_rg=vx_rg+N(j)*Vx(connessioni(e_m(i),j))
         vy_rg=vy_rg+N(j)*Vy(connessioni(e_m(i),j))
       enddo
       x_lg(i)=x_lg(i)+vx_rg*dt
       y_lg(i)=y_lg(i)+vy_rg*dt
     endif
     if(kk.eq.nodi_y_lg.and.e_m(i).eq.0)then
       x_lg(i)=x_lg(i-nodi_x_lg)
       y_lg(i)=y_lg(i-nodi_x_lg)+dim_y_lg
     elseif(kk.eq.nodi_y_lg.and.e_m(i).ne.0)then
       x_lg(i)=x_lg(i-nodi_x_lg)
     endif
   enddo
 enddo
 do i=1,elem_lg
   do j=1,4
     if(j.eq.1.and.x_lg(j).gt.x_lg(j+1))x_lg(j)=x_lg(j+1)-eps
     if(j.eq.1.and.y_lg(j).gt.y_lg(4))y_lg(j)=y_lg(4)-eps
     if(j.eq.2.and.x_lg(j).lt.x_lg(j-1))x_lg(j)=x_lg(j-1)+eps
     if(j.eq.2.and.y_lg(j).gt.y_lg(j+1))y_lg(j)=y_lg(j+1)-eps
     if(j.eq.3.and.x_lg(j).lt.x_lg(j+1))x_lg(j)=x_lg(j+1)+eps
     if(j.eq.3.and.y_lg(j).lt.y_lg(j-1))y_lg(j)=y_lg(j-1)+eps
     if(j.eq.4.and.x_lg(j).gt.x_lg(j-1))x_lg(j)=x_lg(j-1)-eps
     if(j.eq.4.and.y_lg(j).lt.y_lg(1))y_lg(j)=y_lg(1)+eps
   enddo
 enddo

 end subroutine Advection_lgrid

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

end program FALCON

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     18 - FUNCTIONS
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 function molten(a,b,c,d,e,f,g,x)
 double precision :: molten,x,a,b,c,d,e,f,g
 molten=-a+b+c*x-d*(e/(f*(1.d0-x)+x))**g
 end function

 function delta(a,b,c)
 double precision :: delta,a,b,c
 delta=(b**2.d0)-4.d0*a*c
 end function

 function roots(a,b,d)
 double precision :: roots,a,b,d
 roots=(-b+d)/(2.d0*a)
 end function