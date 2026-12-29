# Names that a `.win` file may contain, in lower case: the parameter tables of the Wannier90 user
# guide (wannier90.x and postw90.x), names that the program accepts although the guide omits them,
# and names read by this package. `_validate_win` (io.jl) uses them to tell an input that is
# merely unsupported here (a warning) from a typing error (an error with a suggestion).

const W90_KNOWN_KEYWORDS = Set{String}(split("""
    num_wann num_bands mp_grid gamma_only spinors
    shell_list search_shells num_shells kmesh_tol skip_b1_tests kmesh_shell_from_file
    search_supcell_size higher_order_n higher_order_nearest_shells

    postproc_setup cp_pp exclude_bands select_projections auto_projections restart iprint
    length_unit energy_unit wvfn_formatted spin devel_flag timing_level optimisation unlucky
    translate_home_cell write_xyz write_vdw_data write_hr_diag

    dis_win_min dis_win_max dis_froz_min dis_froz_max dis_froz_proj dis_proj_min dis_proj_max
    dis_proj_auto dis_proj_auto_num_classes dis_num_iter dis_mix_ratio dis_conv_tol
    dis_conv_window dis_spheres_num dis_spheres_first_wann

    num_iter num_cg_steps conv_window conv_tol conv_noise_amp conv_noise_num precond
    num_dump_cycles num_print_cycles write_r2mn write_proj guiding_centres num_guide_cycles
    num_no_guide_iter trial_step fixed_step use_bloch_phases site_symmetry symmetrize_eps
    slwf_num slwf_constrain slwf_lambda use_ss_functional

    wannier_plot wannier_plot_list wannier_plot_supercell wannier_plot_format wannier_plot_mode
    wannier_plot_radius wannier_plot_scale wannier_plot_spinor_mode wannier_plot_spinor_phase
    bands_plot bands_num_points bands_plot_format bands_plot_project bands_plot_mode
    bands_plot_dim fermi_surface_plot fermi_surface_num_points fermi_surface_plot_format
    fermi_energy fermi_energy_min fermi_energy_max fermi_energy_step
    hr_plot write_hr write_rmn write_bvec write_tb write_ndegen_applied write_u_matrices
    hr_cutoff dist_cutoff dist_cutoff_hc dist_cutoff_mode translation_centre_frac
    use_ws_distance ws_distance_tol ws_search_size one_dim_axis

    transport transport_mode tran_win_min tran_win_max tran_energy_step tran_num_bb tran_num_ll
    tran_num_rr tran_num_cc tran_num_lc tran_num_cr tran_num_cell_ll tran_num_cell_rr
    tran_num_bandc tran_write_ht tran_read_ht tran_easy_fix tran_use_same_lead
    tran_group_threshold

    kmesh kmesh_spacing wanint_kpoint_file effective_model adpt_smr adpt_smr_fac adpt_smr_max
    smr_type smr_fixed_en_width smr_max_arg num_elec_per_state scissors_shift num_valence_bands
    spin_decomp spin_axis_polar spin_axis_azimuth spin_moment spin_kmesh spin_kmesh_spacing
    uhu_formatted spn_formatted transl_inv transl_inv_full use_degen_pert degen_thr

    dos dos_task dos_energy_min dos_energy_max dos_energy_step dos_project dos_kmesh
    dos_kmesh_spacing dos_adpt_smr dos_adpt_smr_fac dos_adpt_smr_max dos_smr_type
    dos_smr_fixed_en_width

    kpath kpath_task kpath_num_points kpath_bands_colour
    kslice kslice_task kslice_corner kslice_b1 kslice_b2 kslice_2dkmesh kslice_fermi_lines_colour

    berry berry_task berry_kmesh berry_kmesh_spacing berry_curv_unit berry_curv_adpt_kmesh
    berry_curv_adpt_kmesh_thresh
    kubo_freq_min kubo_freq_max kubo_freq_step kubo_eigval_max kubo_adpt_smr kubo_adpt_smr_fac
    kubo_adpt_smr_max kubo_smr_type kubo_smr_fixed_en_width
    sc_eta sc_phase_conv sc_w_thr sc_use_eta_corr
    shc_freq_scan shc_method shc_alpha shc_beta shc_gamma shc_bandshift shc_bandshift_firstband
    shc_bandshift_energyshift
    tetrahedron_method tetrahedron_cutoff tetrahedron_correction tetrahedron_higher_correction
    tetrahedron_avoid_degeneracy
    kdotp_kpoint kdotp_num_bands kdotp_bands calc_only_a

    gyrotropic gyrotropic_task gyrotropic_kmesh gyrotropic_kmesh_spacing gyrotropic_freq_min
    gyrotropic_freq_max gyrotropic_freq_step gyrotropic_eigval_max gyrotropic_degen_thresh
    gyrotropic_smr_type gyrotropic_smr_fixed_en_width gyrotropic_smr_max_arg
    gyrotropic_band_list gyrotropic_box_center gyrotropic_box_b1 gyrotropic_box_b2
    gyrotropic_box_b3

    boltzwann boltz_kmesh boltz_kmesh_spacing boltz_2d_dir boltz_relax_time boltz_mu_min
    boltz_mu_max boltz_mu_step boltz_temp_min boltz_temp_max boltz_temp_step
    boltz_tdf_energy_step boltz_tdf_smr_type boltz_tdf_smr_fixed_en_width boltz_calc_also_dos
    boltz_dos_energy_min boltz_dos_energy_max boltz_dos_energy_step boltz_dos_smr_type
    boltz_dos_adpt_smr boltz_dos_adpt_smr_fac boltz_dos_adpt_smr_max
    boltz_dos_smr_fixed_en_width boltz_bandshift boltz_bandshift_firstband
    boltz_bandshift_energyshift

    geninterp geninterp_alsofirstder geninterp_single_file
    """))

const W90_KNOWN_BLOCKS = Set{String}(split("""
    unit_cell_cart atoms_cart atoms_frac kpoints nnkpts projections dis_spheres slwf_centres
    kpoint_path explicit_kpath explicit_kpath_labels
    """))
