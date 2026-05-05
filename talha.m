clear all; clc;

fprintf('==========================================\n');
fprintf('   FINITE ELEMENT ANALYSIS SOLVER (FIXED)\n');
fprintf('==========================================\n');

%% ---------------------------------------------------------------
%  1. PROBLEM DIMENSION & ELEMENT SELECTION
%% ---------------------------------------------------------------
dim       = safe_input_list('Problem dimension (1, 2, or 3): ', [1,2,3]);
is_hybrid = safe_input_list('Hybrid problem? (1=Yes, 0=No): ', [0,1]);
element_choice = 0;
if dim == 3
    fprintf('NOTE: 3D supports Bar (truss) elements only.\n');
    element_choice = 2;
elseif is_hybrid == 1
    fprintf('Hybrid mode: element type selected per-element.\n');
else
    fprintf('1=Spring  2=Bar (Truss)  3=Beam (Frame)\n');
    element_choice = safe_input_list('Select element type (1/2/3): ', [1,2,3]);
end

if dim == 1
    if is_hybrid == 1,          dof_per_node = 3;
    elseif element_choice == 3, dof_per_node = 2;
    else,                        dof_per_node = 1;
    end
elseif dim == 2
    if is_hybrid == 1 || element_choice == 3, dof_per_node = 3;
    else,                                       dof_per_node = 2;
    end
else
    dof_per_node = 3;
end

min_nodes = 2;
num_nodes = 0;
while num_nodes < min_nodes
    num_nodes = safe_input_nonneg_int( ...
        sprintf('Number of nodes (min %d): ', min_nodes), min_nodes, 100000);
end
total_dof = num_nodes * dof_per_node;
fprintf('DOFs/node: %d | Total DOFs: %d\n', dof_per_node, total_dof);

%% ---------------------------------------------------------------
%  2. UNIT SYSTEM
%% ---------------------------------------------------------------
fprintf('\n1=SI (m/N/Pa)  2=mm (mm/N/MPa)  3=US (in/lb/psi)\n');
unit_choice = safe_input_list('Unit system (1/2/3): ', [1,2,3]);
[L_unit,E_unit,A_unit,I_unit,F_unit,U_unit] = unit_strings(unit_choice);
fprintf('Units: %s / %s / %s\n', L_unit, F_unit, E_unit);

fprintf('\n--- Load sign convention ---\n');
fprintf('1. Standard FEA  (+Y = upward)\n');
fprintf('2. Gravity-down  (+Y = downward)\n');
sign_convention = safe_input_list('Convention (1 or 2): ', [1,2]);
conv_sign = 2*(sign_convention==1) - 1;
if sign_convention==1, conv_desc='+Y=UP (FEA standard)';
else,                  conv_desc='+Y=DOWN (gravity)'; end
fprintf('Locked: %s\n', conv_desc);

fprintf('\n--- SFD sign convention ---\n');
fprintf('1. FEA standard (upward force on left face = positive)\n');
fprintf('2. Traditional  (downward force on left face = positive)\n');
sfd_conv = safe_input_list('SFD convention (1/2): ', [1,2]);
sfd_flip = (sfd_conv == 2);

fprintf('\n--- BMD sign convention ---\n');
fprintf('1. Sagging positive (hogging shown below baseline)\n');
fprintf('2. Hogging positive\n');
bmd_conv = safe_input_list('BMD convention (1/2): ', [1,2]);
bmd_flip = (bmd_conv == 2);
fprintf('SFD: %s | BMD: %s\n\n', ...
    choose_str(sfd_conv==1,'FEA standard','Traditional'), ...
    choose_str(bmd_conv==1,'Sagging +','Hogging +'));

%% ---------------------------------------------------------------
%  3. NODE COORDINATES
%% ---------------------------------------------------------------
nodes     = zeros(num_nodes, dim);
coord_str = 'xyz';
for i = 1:num_nodes
    while true
        ci = safe_input_vector( ...
            sprintf('Node %d [%s] (%s): ', i, coord_str(1:dim), L_unit), dim);
        dup = false;
        for j = 1:i-1
            if norm(ci - nodes(j,:)) < 1e-9
                fprintf('Duplicate of Node %d.\n', j); dup=true; break
            end
        end
        if ~dup, nodes(i,:) = ci; break, end
    end
end

%% ---------------------------------------------------------------
%  4. ELEMENT ASSEMBLY
%% ---------------------------------------------------------------
fprintf('\n--- Element assembly ---\n');
num_elements = safe_input_nonneg_int('Number of elements: ', 1, 100000);

MAX_SPRINGS  = num_nodes * dof_per_node;
MAX_INCLINED = num_nodes;

element_storage      = zeros(num_elements, 10);
element_types        = zeros(num_elements, 1);
element_lengths      = zeros(num_elements, 1);
element_dcos         = zeros(num_elements, dim);
element_udl_i        = zeros(num_elements, 1);
element_udl_j        = zeros(num_elements, 1);
nodes_used           = false(num_nodes, 1);
type_names           = {'Spring','Bar','Beam'};
release_i            = zeros(num_elements, 1);
release_j            = zeros(num_elements, 1);
patch_data           = zeros(num_elements, 4);
fef_full_store       = cell(num_elements, 1);

spring_storage_buf   = zeros(MAX_SPRINGS,  3);
inclined_nodes_buf   = zeros(MAX_INCLINED, 1);
inclined_angles_buf  = zeros(MAX_INCLINED, 1);
n_springs            = 0;
n_inclined           = 0;

hinge_rotations      = cell(num_elements, 1);

dof_type_labels = build_dof_labels(dof_per_node, dim);

% Triplet storage for sparse assembly
tri_i = []; tri_j = []; tri_v = [];

for k = 1:num_elements
    while true
        fprintf('\n--- Element %d ---\n', k);
        ni = safe_input_int('  Node i: ', 1, num_nodes);
        nj = safe_input_int('  Node j: ', 1, num_nodes);
        if ni == nj, fprintf('Nodes must differ.\n'); continue, end
        dup = false;
        for m = 1:k-1
            ei=element_storage(m,2); ej=element_storage(m,3);
            if (ni==ei&&nj==ej)||(nj==ei&&ni==ej)
                fprintf('Element %d already uses %d-%d.\n',m,ni,nj); dup=true; break
            end
        end
        if dup, continue, end
        vec = nodes(nj,:)-nodes(ni,:); L = norm(vec);
        if L<=1e-10, fprintf('Zero-length element.\n'); continue, end
        dc = vec/L;

        [E_v,A_v,I_v,c_v,Q_v,b_v,et,ok,rel_i_el,rel_j_el] = ...
            input_element_props(dim, is_hybrid, element_choice, L, ...
                                L_unit, E_unit, A_unit, I_unit, F_unit);
        if ~ok, continue, end

        element_storage(k,1:10) = [k, ni, nj, E_v, A_v, I_v, et, c_v, Q_v, b_v];
        element_types(k)   = et;
        element_lengths(k) = L;
        element_dcos(k,:)  = dc;
        release_i(k)       = rel_i_el;
        release_j(k)       = rel_j_el;

        % FIX #1: build_condensed_elem_K now has a proper et==1 branch
        [K_loc, idx] = build_condensed_elem_K(ni, nj, E_v, A_v, I_v, L, dc, ...
            dim, is_hybrid, dof_per_node, et, rel_i_el, rel_j_el);

        [rr, cc] = ndgrid(idx, idx);
        tri_i = [tri_i; rr(:)];
        tri_j = [tri_j; cc(:)];
        tri_v = [tri_v; K_loc(:)];

        nodes_used([ni,nj]) = true;
        break
    end
end

K_global = sparse(tri_i, tri_j, tri_v, total_dof, total_dof);
K_struct = K_global;   % K_struct now correctly includes spring element stiffness

% FIX #3: apply_hybrid_fictitious REMOVED.
% Unstabilised DOFs are detected and reported by stability_audit_svd,
% which prompts the user to add constraints instead of silently corrupting
% the solution with a fictitious diagonal penalty.
K_original = K_global;

print_element_summary(element_storage, element_types, type_names, ...
    num_elements, release_i, release_j, F_unit, L_unit, E_unit, A_unit, I_unit);

F_applied = zeros(total_dof,1);
F_fef     = zeros(total_dof,1);
edit_mode = safe_input_list('\nEdit any element? (1=Yes, 0=No): ', [0,1]);
while edit_mode == 1
    edit_id = safe_input_int(sprintf('Element to edit (1-%d): ', num_elements), 1, num_elements);
    fprintf('Current: %d->%d  %s  E=%.3e A=%.3e I=%.3e  rel=(%d,%d)\n', ...
        element_storage(edit_id,2), element_storage(edit_id,3), ...
        type_names{element_storage(edit_id,7)}, ...
        element_storage(edit_id,4), element_storage(edit_id,5), element_storage(edit_id,6), ...
        release_i(edit_id), release_j(edit_id));

    what   = safe_input_list('1=Properties  2=Nodes+Properties: ',[1,2]);
    ni_new = element_storage(edit_id,2);
    nj_new = element_storage(edit_id,3);
    if what==2
        ni_new = safe_input_int('New Node i: ',1,num_nodes);
        nj_new = safe_input_int('New Node j: ',1,num_nodes);
        if ni_new==nj_new
            fprintf('Nodes must differ.\n');
            edit_mode=safe_input_list('Edit another? ',[0,1]); continue
        end
    end
    vec_new=nodes(nj_new,:)-nodes(ni_new,:); L_new=norm(vec_new);
    if L_new<=1e-10
        fprintf('Zero length.\n');
        edit_mode=safe_input_list('Edit another? ',[0,1]); continue
    end

    if patch_data(edit_id,4)==1 && ~isempty(fef_full_store{edit_id})
        old_ni = element_storage(edit_id,2); old_nj = element_storage(edit_id,3);
        old_dc = element_dcos(edit_id,:);
        old_rel_i = release_i(edit_id); old_rel_j = release_j(edit_id);
        [f_cond_old,~] = condense_fef(fef_full_store{edit_id}, ...
            beam_full_k(element_storage(edit_id,4)*element_storage(edit_id,5), ...
                        element_storage(edit_id,4)*element_storage(edit_id,6), ...
                        element_lengths(edit_id), dim, is_hybrid), ...
            old_rel_i, old_rel_j, dim, is_hybrid);
        f_g_old = local_to_global_condensed(f_cond_old, old_dc, dim, ...
            old_rel_i, old_rel_j, dof_per_node, is_hybrid);
        idx_old = get_global_dofs_condensed(old_ni, old_nj, dof_per_node, ...
            old_rel_i, old_rel_j, dim, is_hybrid);
        % Remove the old FEF strictly from the dedicated F_fef vector
        F_fef(idx_old) = F_fef(idx_old) - f_g_old;
    end

    [E_n,A_n,I_n,c_n,Q_n,b_n,et_n,ok2,rel_i_n,rel_j_n] = ...
        input_element_props(dim, is_hybrid, element_choice, L_new, ...
                            L_unit, E_unit, A_unit, I_unit, F_unit);
    if ~ok2
        fprintf('Edit failed.\n');
        edit_mode=safe_input_list('Edit another? ',[0,1]); continue
    end
    element_storage(edit_id,1:10) = [edit_id,ni_new,nj_new,E_n,A_n,I_n,et_n,c_n,Q_n,b_n];
    element_types(edit_id)    = et_n;
    element_lengths(edit_id)  = L_new;
    element_dcos(edit_id,:)   = vec_new/L_new;
    element_udl_i(edit_id)    = 0; element_udl_j(edit_id) = 0;
    patch_data(edit_id,:)     = 0;
    fef_full_store{edit_id}   = [];
    release_i(edit_id)        = rel_i_n;
    release_j(edit_id)        = rel_j_n;

    % FIX #3: rebuild_K no longer calls apply_hybrid_fictitious
    [K_global, K_struct, K_original, nodes_used] = rebuild_K( ...
        element_storage, nodes, dim, is_hybrid, dof_per_node, total_dof, ...
        num_elements, spring_storage_buf(1:n_springs,:), element_types, ...
        num_nodes, release_i, release_j, n_inclined, ...
        inclined_nodes_buf(1:n_inclined), inclined_angles_buf(1:n_inclined));

    fprintf('Element %d updated.\n',edit_id);
    print_element_summary(element_storage,element_types,type_names,...
        num_elements,release_i,release_j, F_unit, L_unit, E_unit, A_unit, I_unit);
    edit_mode=safe_input_list('Edit another? ',[0,1]);
end

%% ---------------------------------------------------------------
%  5. STABILITY PRE-CHECK
%% ---------------------------------------------------------------
fprintf('\n=========================================\n');
fprintf('       STRUCTURAL STABILITY PRE-CHECK    \n');
fprintf('=========================================\n');
if dim==1,     min_el=num_nodes-1;
elseif dim==2, min_el=2*num_nodes-3;
else,          min_el=3*num_nodes-6;
end
fprintf('Nodes:%d  Elements:%d  Min suggested:%d\n', ...
    num_nodes,num_elements,max(1,min_el));
isolated=find(~nodes_used);
if isempty(isolated), fprintf('Connectivity: PASS\n');
else, fprintf('WARNING: isolated nodes [%s]\n',num2str(isolated)); end

%% ---------------------------------------------------------------
%  6. BOUNDARY CONDITIONS, FORCES & SOLVE
%% ---------------------------------------------------------------
fprintf('\n1: Forces/Moments -> Displacements\n');
fprintf('2: Prescribed displacements -> Reactions\n');
mode = safe_input_list('Mode (1 or 2): ', [1,2]);

U                = zeros(total_dof,1);
constrained_dofs = [];
inclined_T_global = eye(total_dof);
inclined_T_built  = false;

fprintf('\n--- DOF mapping ---\n');
for n=1:num_nodes
    fprintf('  Node %d DOFs [%d-%d]: [%s]\n',n,(n-1)*dof_per_node+1,...
        n*dof_per_node,strjoin(dof_type_labels,', '));
end

beam_element_ids  = find(element_types==3);
num_beam_elements = length(beam_element_ids);
spring_dof_list   = zeros(MAX_SPRINGS,2);
n_spring_dofs     = 0;

if mode == 1
    %% MODE 1
    fprintf('\n--- Supports (1=Fixed 2=Pinned 3=Roller 4=Custom) ---\n');
    fixed_dofs   = [];
    num_supports = safe_input_nonneg_int('Number of supports: ',0,num_nodes*dof_per_node);
    for s=1:num_supports
        sup_node = safe_input_int(sprintf('Support %d — Node (1-%d): ',s,num_nodes),1,num_nodes);
        sup_type = safe_input_list('Type (1-4): ',[1,2,3,4]);
        switch sup_type
            case 1, new_dofs=(sup_node-1)*dof_per_node+(1:dof_per_node);
            case 2
                if dof_per_node==1, new_dofs=(sup_node-1)*dof_per_node+1;
                else, new_dofs=(sup_node-1)*dof_per_node+(1:dim); end
            case 3
                for dd=1:dim, fprintf('  %d=%s\n',dd,dof_type_labels{dd}); end
                rol_dir=safe_input_int(sprintf('Direction (1-%d): ',dim),1,dim);
                new_dofs=(sup_node-1)*dof_per_node+rol_dir;
            case 4
                raw_c=input(sprintf('  DOF indices to lock for Node %d: ',sup_node),'s');
                cust=sscanf(strtrim(raw_c),'%f')';
                cust=cust(cust>=1&cust<=dof_per_node&cust==floor(cust));
                new_dofs=(sup_node-1)*dof_per_node+cust;
        end
        fprintf('  Locked: [%s]\n',num2str(new_dofs));
        fixed_dofs=unique([fixed_dofs,new_dofs]);
    end
    raw2=input(sprintf('Extra DOFs to fix (1-%d), Enter=none: ',total_dof),'s');
    extra_fix=sscanf(strtrim(raw2),'%f')';
    extra_fix=extra_fix(extra_fix>=1&extra_fix<=total_dof&extra_fix==floor(extra_fix));
    fixed_dofs=unique([fixed_dofs,extra_fix(:)']);
    constrained_dofs=fixed_dofs;

    if dim>=2
        use_sym=safe_input_list('Symmetry BCs? (1=Yes,0=No): ',[0,1]);
        if use_sym==1
            fprintf('1=X-sym  2=Y-sym'); if dim==3, fprintf('  3=Z-sym'); end; fprintf('\n');
            sym_type=safe_input_int('Type: ',1,dim);
            raw_sn=input('Node IDs on symmetry plane: ','s');
            sym_nodes=sscanf(strtrim(raw_sn),'%f')';
            sym_nodes=sym_nodes(sym_nodes>=1&sym_nodes<=num_nodes);

            sym_trans_dofs = arrayfun(@(n)(n-1)*dof_per_node+sym_type, sym_nodes);
            sym_dofs = sym_trans_dofs;

            if dof_per_node == 3 && dim == 2
                sym_loading = safe_input_list( ...
                    '  Loading type at symmetry plane? (1=Symmetric 2=Anti-symmetric): ', [1,2]);
                if sym_loading == 1
                    sym_rot_dofs = arrayfun(@(n)(n-1)*dof_per_node+3, sym_nodes);
                    sym_dofs = unique([sym_trans_dofs, sym_rot_dofs]);
                    fprintf('  Symmetric loading: locked translation (dir %d) AND rotation.\n', sym_type);
                else
                    sym_dofs = sym_trans_dofs;
                    fprintf('  Anti-symmetric loading: locked translation (dir %d) only.\n', sym_type);
                end
            end

            constrained_dofs=unique([constrained_dofs,sym_dofs]);
            fprintf('  %d symmetry DOFs locked.\n',length(sym_dofs));
        end
    end

    % Spring supports
    add_springs=safe_input_list('Spring supports? (1=Yes,0=No): ',[0,1]);
    if add_springs==1
        num_sp=safe_input_nonneg_int('How many? ',1,MAX_SPRINGS);
        for s=1:num_sp
            sp_node=safe_input_int('  Node: ',1,num_nodes);
            sp_dir =safe_input_int(sprintf('  Direction (1-%d): ',dof_per_node),1,dof_per_node);
            sp_k   =safe_input_positive('  Stiffness k: ');
            dof_idx=(sp_node-1)*dof_per_node+sp_dir;
            n_springs=n_springs+1;
            spring_storage_buf(n_springs,:)=[sp_node,sp_dir,sp_k];
            K_global(dof_idx,dof_idx)=K_global(dof_idx,dof_idx)+sp_k;
            n_spring_dofs=n_spring_dofs+1;
            spring_dof_list(n_spring_dofs,:)=[dof_idx,sp_k];
            constrained_dofs=unique([constrained_dofs,dof_idx]);
            fprintf('  Spring k=%.4e at DOF %d\n',sp_k,dof_idx);
        end
    end

    % Inclined supports (2D only)
    if dim==2
        add_inc=safe_input_list('Inclined supports? (1=Yes,0=No): ',[0,1]);
        if add_inc==1
            num_inc=safe_input_nonneg_int('How many? ',1,num_nodes);
            for ic=1:num_inc
                inc_node =safe_input_int('  Node: ',1,num_nodes);
                inc_angle=safe_input_scalar('  Angle from global X (deg): ');
                n_inclined=n_inclined+1;
                inclined_nodes_buf(n_inclined)  = inc_node;
                inclined_angles_buf(n_inclined) = inc_angle;
                theta_inc=deg2rad(inc_angle);
                ci_r=cos(theta_inc); si_r=sin(theta_inc);
                d1=(inc_node-1)*dof_per_node+1;
                d2=(inc_node-1)*dof_per_node+2;
                inclined_T_global(d1,d1)= ci_r; inclined_T_global(d1,d2)=-si_r;
                inclined_T_global(d2,d1)= si_r; inclined_T_global(d2,d2)= ci_r;
                constrained_dofs=unique([constrained_dofs,d1]);
                fprintf('  Inclined Node %d, %.1f deg — DOF %d locked.\n', ...
                    inc_node,inc_angle,d1);
            end
            T_sp=sparse(inclined_T_global);
            K_global  = T_sp*K_global*T_sp';
            K_struct  = T_sp*K_struct*T_sp';
            inclined_T_built=true;
            fprintf('\n--- DOF labels (post-rotation) ---\n');
            for n=1:num_nodes
                is_inc = any(inclined_nodes_buf(1:n_inclined)==n);
                if is_inc
                    fprintf('  Node %d [INCLINED]: DOF %d=n''  DOF %d=t''\n',...
                        n,(n-1)*dof_per_node+1,(n-1)*dof_per_node+2);
                else
                    fprintf('  Node %d: [%s]\n',n,strjoin(dof_type_labels,', '));
                end
            end
        end
    end

    % FIX #3: stability_audit_svd is now the sole mechanism for detecting
    % and resolving rigid body modes. No fictitious stiffness is added anywhere.
    [K_global, constrained_dofs] = stability_audit_svd(K_global, constrained_dofs, total_dof);
    free_dofs = setdiff(1:total_dof, constrained_dofs);

    if ~isempty(free_dofs)
        fprintf('\n--- Point loads (convention: %s) ---\n',conv_desc);
        fprintf('NOTE: enter loads in the frame whose DOF labels were shown above.\n');
        fprintf('      (For inclined nodes that is the rotated n''-t'' frame.)\n');
        num_forces=safe_input_nonneg_int('Number of point loads (0=none): ',0,total_dof);
        for f=1:num_forces
            while true
                node_t=safe_input_int('  Node: ',1,num_nodes);
                dir=safe_input_int(sprintf('  DOF dir (1-%d): ',dof_per_node),1,dof_per_node);
                dof_f=(node_t-1)*dof_per_node+dir;
                if ismember(dof_f,constrained_dofs)
                    fprintf('  DOF %d is constrained.\n',dof_f); continue
                end
                lbl=dof_type_labels{dir};
                if contains(lbl,'theta')||contains(lbl,'Rot'), lu=[F_unit,'.',L_unit];
                else, lu=F_unit; end
                mag=safe_input_scalar(sprintf('  Magnitude (%s, %s): ',lu,conv_desc));
                F_applied(dof_f) = F_applied(dof_f) + mag;
                fprintf('  Applied %.4e %s at Node %d DOF %d\n',mag,lu,node_t,dof_f);
                break
            end
        end

        % --- Distributed loads ---
        if num_beam_elements>0
            add_dist=safe_input_list('Distributed loads on beams? (1=Yes,0=No): ',[0,1]);
            if add_dist==1
                fprintf('Beam elements: %s\n',num2str(beam_element_ids'));
                fprintf('1=Uniform  2=Trapezoidal  3=Patch\n');
                load_profile=safe_input_list('Profile (1/2/3): ',[1,2,3]);
                num_udl=safe_input_nonneg_int( ...
                    sprintf('How many beams with UDL? (max %d): ',num_beam_elements),...
                    1,num_beam_elements);
                applied_udl_els=zeros(num_udl,1); n_app=0;

                for ud=1:num_udl
                    udl_el=-1;
                    while udl_el<0
                        udl_el=safe_input_int('  Element ID: ',1,num_elements);
                        if element_types(udl_el)~=3
                            fprintf('Not a Beam.\n'); udl_el=-1; continue
                        end
                        if any(applied_udl_els(1:n_app)==udl_el)
                            fprintf('Already loaded.\n'); udl_el=-1; continue
                        end
                    end
                    n_app=n_app+1; applied_udl_els(n_app)=udl_el;

                    L_ud   = element_lengths(udl_el);
                    ni_ud  = element_storage(udl_el,2);
                    nj_ud  = element_storage(udl_el,3);
                    dc_ud  = element_dcos(udl_el,:);
                    c_ud   = dc_ud(1);
                    s_ud   = 0; if dim>=2, s_ud=dc_ud(2); end
                    alpha_el = atan2(s_ud,c_ud);
                    rel_i_u  = release_i(udl_el);
                    rel_j_u  = release_j(udl_el);
                    EA_ud    = element_storage(udl_el,4)*element_storage(udl_el,5);
                    EI_ud    = element_storage(udl_el,4)*element_storage(udl_el,6);

                    fprintf('\n  UDL frame for Element %d:\n',udl_el);
                    fprintf('  1. Global Y  2. Global X  3. Local\n');
                    udl_frame=safe_input_list('  Frame (1/2/3): ',[1,2,3]);

                    switch load_profile
                        case 1
                            w_user=safe_input_scalar(sprintf('  w (force/length, %s): ',conv_desc));
                            w_int=conv_sign*w_user; w_i=w_int; w_j=w_int;
                        case 2
                            w_ui=safe_input_scalar(sprintf('  w at Node %d (start, %s): ',ni_ud,conv_desc));
                            w_uj=safe_input_scalar(sprintf('  w at Node %d (end, %s): ',nj_ud,conv_desc));
                            w_i=conv_sign*w_ui; w_j=conv_sign*w_uj;
                        case 3
                            fprintf('  Patch — measured from Node %d end.\n',ni_ud);
                            w_up=safe_input_scalar(sprintf('  Intensity (%s): ',conv_desc));
                            w_patch_int=conv_sign*w_up;
                            a_p=safe_input_scalar(sprintf('  Start (0 to %.4f %s): ',L_ud,L_unit));
                            b_p=safe_input_scalar(sprintf('  End (%.4f to %.4f %s): ',a_p,L_ud,L_unit));
                            b_p=min(b_p,L_ud); a_p=max(0,a_p);
                            if b_p<=a_p, a_p=0; b_p=L_ud; end
                            patch_data(udl_el,:)=[a_p,b_p,w_patch_int,1];
                            w_i=0; w_j=0;
                    end

                    element_udl_i(udl_el)=w_i;
                    element_udl_j(udl_el)=w_j;

                    if load_profile~=3
                        switch udl_frame
                            case 1  % Global Y
                                w_trans_i =  w_i * cos(alpha_el);
                                w_trans_j =  w_j * cos(alpha_el);
                                w_axial_i = -w_i * sin(alpha_el);
                                w_axial_j = -w_j * sin(alpha_el);
                            case 2  % Global X
                                w_trans_i = -w_i * sin(alpha_el);
                                w_trans_j = -w_j * sin(alpha_el);
                                w_axial_i =  w_i * cos(alpha_el);
                                w_axial_j =  w_j * cos(alpha_el);
                            case 3  % Local
                                w_trans_i = w_i; w_trans_j = w_j;
                                w_axial_i = 0;   w_axial_j = 0;
                        end
                        f_fef_loc = compute_fef_trapezoidal_full( ...
                            w_trans_i, w_trans_j, w_axial_i, w_axial_j, L_ud, dim, is_hybrid);
                        fef_full_store{udl_el} = f_fef_loc;
                    else
                        f_fef_loc = compute_fef_patch(w_patch_int, a_p, b_p, L_ud, dim, is_hybrid);
                        fef_full_store{udl_el} = f_fef_loc;
                    end

                    K_full_ud = beam_full_k(EA_ud, EI_ud, L_ud, dim, is_hybrid);
                    [f_fef_cond,~] = condense_fef(f_fef_loc, K_full_ud, ...
                        rel_i_u, rel_j_u, dim, is_hybrid);

                    f_fg = local_to_global_condensed(f_fef_cond, dc_ud, dim, ...
                        rel_i_u, rel_j_u, dof_per_node, is_hybrid);
                    idx_udl = get_global_dofs_condensed(ni_ud, nj_ud, dof_per_node, ...
                        rel_i_u, rel_j_u, dim, is_hybrid);

                    F_fef(idx_udl) = F_fef(idx_udl) + f_fg;
         
                    fprintf('  FEFs applied for element %d.\n',udl_el);
                end
            end
        end
    end

    if inclined_T_built
        F_solver = inclined_T_global * (F_applied + F_fef);
    else
        F_solver = F_applied + F_fef;
    end

    [U, solve_ok] = solve_system(K_global, F_solver, constrained_dofs, total_dof, ...
        inclined_T_built, inclined_T_global);
    if ~solve_ok
        fprintf('\n*** SOLVE FAILED. Check BCs and model. Exiting. ***\n'); return
    end

 %  RE-SOLVE LOOP: Edit supports and loads without re-entering model
    %% ---------------------------------------------------------------
    while true
        redo = safe_input_list('\nEdit supports/loads and re-solve? (1=Yes, 0=No): ', [0,1]);
        if redo == 0, break, end

        edit_what = safe_input_list('Edit: 1=Supports  2=Point loads  3=Both: ', [1,2,3]);

        %% --- Re-edit supports ---
        if edit_what == 1 || edit_what == 3

            fprintf('\nCurrent constrained DOFs: [%s]\n', num2str(constrained_dofs));
            sup_action = safe_input_list('1=Add constraint  2=Remove constraint  3=Both: ', [1,2,3]);

            if sup_action == 1 || sup_action == 3
                raw_add = input(sprintf('DOFs to add (1-%d, space-separated): ', total_dof), 's');
                add_d = sscanf(strtrim(raw_add), '%f')';
                add_d = add_d(add_d>=1 & add_d<=total_dof & add_d==floor(add_d));
                add_d = setdiff(add_d, constrained_dofs);
                constrained_dofs = unique([constrained_dofs, add_d]);
                fprintf('Added: [%s]  New constrained: [%s]\n', num2str(add_d), num2str(constrained_dofs));
            end

            if sup_action == 2 || sup_action == 3
                fprintf('Current constrained DOFs: [%s]\n', num2str(constrained_dofs));
                raw_rem = input('DOFs to remove (space-separated): ', 's');
                rem_d = sscanf(strtrim(raw_rem), '%f')';
                rem_d = rem_d(rem_d>=1 & rem_d<=total_dof & rem_d==floor(rem_d));
                constrained_dofs = setdiff(constrained_dofs, rem_d);
                fprintf('Removed: [%s]  New constrained: [%s]\n', ...
                    num2str(rem_d), num2str(constrained_dofs));
            end
        end

        %% --- Re-edit point loads ---
        if edit_what == 2 || edit_what == 3

            fprintf('\nCurrent F_applied (non-zero entries):\n');
            nz = find(F_applied ~= 0);
            if isempty(nz)
                fprintf('  (none)\n');
            else
                for ii = nz'
                    n_r = ceil(ii/dof_per_node);
                    d_r = mod(ii-1,dof_per_node)+1;
                    fprintf('  DOF %d (Node %d, %s): %.4e\n', ...
                        ii, n_r, dof_type_labels{d_r}, F_applied(ii));
                end
            end

            load_action = safe_input_list(...
                '1=Add load  2=Clear a DOF  3=Clear all  4=Add and clear: ', [1,2,3,4]);

            if load_action == 3
                F_applied = zeros(total_dof, 1);
                fprintf('All point loads cleared.\n');
            end

            if load_action == 2 || load_action == 4
                raw_cl = input(sprintf('DOFs to clear (1-%d, space-separated): ', total_dof), 's');
                cl_d = sscanf(strtrim(raw_cl), '%f')';
                cl_d = cl_d(cl_d>=1 & cl_d<=total_dof & cl_d==floor(cl_d));
                F_applied(cl_d) = 0;
                fprintf('Cleared DOFs: [%s]\n', num2str(cl_d));
            end

            if load_action == 1 || load_action == 4
                n_new = safe_input_nonneg_int('Number of new point loads to add: ', 1, total_dof);
                for f = 1:n_new
                    while true
                        node_t = safe_input_int('  Node: ', 1, num_nodes);
                        dir    = safe_input_int(sprintf('  DOF dir (1-%d): ', dof_per_node), ...
                                                1, dof_per_node);
                        dof_f  = (node_t-1)*dof_per_node + dir;
                        if ismember(dof_f, constrained_dofs)
                            fprintf('  DOF %d is constrained — cannot load.\n', dof_f);
                            continue
                        end
                        lbl = dof_type_labels{dir};
                        if contains(lbl,'theta')||contains(lbl,'Rot')
                            lu = [F_unit,'.',L_unit];
                        else
                            lu = F_unit;
                        end
                        mag = safe_input_scalar(sprintf('  Magnitude (%s, %s): ', lu, conv_desc));
                        F_applied(dof_f) = F_applied(dof_f) + mag;
                        fprintf('  Added %.4e %s at Node %d DOF %d\n', mag, lu, node_t, dof_f);
                        break
                    end
                end
            end
        end

        %% --- Re-run stability audit and re-solve ---
        [K_global, constrained_dofs] = stability_audit_svd(K_global, constrained_dofs, total_dof);

        if inclined_T_built
            F_solver = inclined_T_global * (F_applied + F_fef);
        else
            F_solver = F_applied + F_fef;
        end

        [U, solve_ok] = solve_system(K_global, F_solver, constrained_dofs, total_dof, ...
            inclined_T_built, inclined_T_global);
        if ~solve_ok
            fprintf('\n*** RE-SOLVE FAILED. Check BCs and model. ***\n');
            continue
        end
        fprintf('\nRe-solve successful. Proceeding to post-processing.\n');
    end

else

    %% MODE 2
    fprintf('\n--- Prescribed displacements ---\n');
    num_presc=safe_input_nonneg_int('Number of prescribed DOFs: ',1,total_dof);
    presc_dofs=zeros(num_presc,1); presc_vals=zeros(num_presc,1);
    for p=1:num_presc
        presc_dofs(p)=safe_input_int(sprintf('  DOF %d (1-%d): ',p,total_dof),1,total_dof);
        presc_vals(p)=safe_input_scalar(sprintf('  Value (%s): ',U_unit));
    end
    constrained_dofs=presc_dofs';
    U(presc_dofs)=presc_vals;

    add_springs_m2=safe_input_list('Spring supports? (1=Yes,0=No): ',[0,1]);
    if add_springs_m2==1
        num_sp2=safe_input_nonneg_int('How many? ',1,MAX_SPRINGS);
        for s=1:num_sp2
            sp_node=safe_input_int('  Node: ',1,num_nodes);
            sp_dir =safe_input_int(sprintf('  Direction (1-%d): ',dof_per_node),1,dof_per_node);
            sp_k   =safe_input_positive('  Stiffness k: ');
            dof_idx=(sp_node-1)*dof_per_node+sp_dir;
            n_springs=n_springs+1;
            spring_storage_buf(n_springs,:)=[sp_node,sp_dir,sp_k];
            K_global(dof_idx,dof_idx)=K_global(dof_idx,dof_idx)+sp_k;
        end
    end

    [K_global,constrained_dofs]=stability_audit_svd(K_global,constrained_dofs,total_dof);
    free_dofs=setdiff(1:total_dof,constrained_dofs);
    F_total = F_applied + F_fef; 
    F_eff = F_total(free_dofs) - K_global(free_dofs,constrained_dofs)*U(constrained_dofs);
    try
        U2=K_global(free_dofs,free_dofs)\F_eff;
        if any(isnan(U2))||any(isinf(U2))
            fprintf('Inf/NaN in solution.\n'); return
        end
        U(free_dofs)=U2; fprintf('SUCCESS.\n');
    catch ME
        fprintf('ERROR: %s\n',ME.message); return
    end
end

%% ---------------------------------------------------------------
%  7. POST-PROCESSING — REACTIONS
%% ---------------------------------------------------------------
F_structural = F_applied; 
for k = 1:num_elements
    if element_types(k) ~= 3, continue, end % Guard: only beams carry FEFs

    % Identify source of FEF (Stored or Re-calculated)
    if ~isempty(fef_full_store{k})
        f_fef_src = fef_full_store{k};
    elseif element_udl_i(k) ~= 0 || element_udl_j(k) ~= 0
        f_fef_src = compute_fef_trapezoidal(element_udl_i(k), ...
            element_udl_j(k), element_lengths(k), dim, is_hybrid);
    else
        continue
    end

    idx_k = get_global_dofs_condensed(element_storage(k,2), element_storage(k,3), ...
        dof_per_node, release_i(k), release_j(k), dim, is_hybrid);

    % Properly condense with two outputs
    [f_fef_c, ~] = condense_fef(f_fef_src, ...
        beam_full_k(element_storage(k,4)*element_storage(k,5), ...
                    element_storage(k,4)*element_storage(k,6), ...
                    element_lengths(k), dim, is_hybrid), ...
        release_i(k), release_j(k), dim, is_hybrid);

    f_g = local_to_global_condensed(f_fef_c, element_dcos(k,:), dim, ...
        release_i(k), release_j(k), dof_per_node, is_hybrid);

    F_structural(idx_k) = F_structural(idx_k) - f_g;
end

% Final reaction calculation
if inclined_T_built
    R = K_struct * (inclined_T_global * U) - F_structural;
    R = inclined_T_global' * R;
else
    R = K_struct * U - F_structural;
end

fprintf('\n=========================================\n');
fprintf('         FINAL NODAL DISPLACEMENTS       \n');
fprintf('=========================================\n');
for n=1:num_nodes
    dofs=(n-1)*dof_per_node+(1:dof_per_node);
    fprintf('  Node %d: ',n);
    for d=1:dof_per_node
        fprintf('%s=%.6e  ',dof_type_labels{d},U(dofs(d)));
    end
    fprintf('\n');
end

fprintf('\n--- Reactions (structural members only) ---\n');
for cd=constrained_dofs
    n_r=ceil(cd/dof_per_node);
    d_r=mod(cd-1,dof_per_node)+1;
    fprintf('  DOF %d (Node %d, %s): R = %.6e\n',cd,n_r,dof_type_labels{d_r},R(cd));
end

if n_spring_dofs>0
    fprintf('\n--- Spring support reactions ---\n');
    for s=1:n_spring_dofs
        dof_idx=spring_dof_list(s,1); sp_k=spring_dof_list(s,2);
        n_r=ceil(dof_idx/dof_per_node);
        d_r=mod(dof_idx-1,dof_per_node)+1;
        fprintf('  DOF %d (Node %d, %s) spring: R = %.6e\n', ...
            dof_idx,n_r,dof_type_labels{d_r},sp_k*U(dof_idx));
    end
end

fprintf('\n--- Equilibrium ---\n');
R_check = K_global * U - (F_applied + F_fef);

eq_ok = true;
tol_eq = 1e-6 * (max(abs(F_applied + F_fef)) + 1);

% Recompute free_dofs in case constrained_dofs changed in re-solve loop
free_dofs = setdiff(1:total_dof, constrained_dofs);
free_mask = false(1, total_dof);
free_mask(free_dofs) = true;

for d = 1:dof_per_node
    relevant = (mod((1:total_dof)-1, dof_per_node) + 1) == d;
    relevant_free = relevant & free_mask;
    resid = sum(abs(R_check(relevant_free)));
    if resid > tol_eq
        fprintf('  DOF-type %d (%s): residual = %.4e  WARNING\n', ...
            d, dof_type_labels{d}, resid);
        eq_ok = false;
    end
end
if eq_ok, fprintf('  Equilibrium: PASS\n'); end

%% ---------------------------------------------------------------
%  8. INTERNAL FORCES, HINGE ROTATIONS & STRESSES
%% ---------------------------------------------------------------
fprintf('\n=========================================\n');
fprintf('    INTERNAL MEMBER FORCES & STRESSES    \n');
fprintf('=========================================\n');

internal_forces = struct();

for k=1:num_elements
    ni_k =element_storage(k,2); nj_k=element_storage(k,3);
    E_k  =element_storage(k,4); A_k =element_storage(k,5);
    I_k  =element_storage(k,6); et_k=element_storage(k,7);
    c_val=element_storage(k,8); Q_val=element_storage(k,9);
    b_val=element_storage(k,10);
    L_k  =element_lengths(k);
    dc_k =element_dcos(k,:);
    rel_i_k=release_i(k); rel_j_k=release_j(k);
    wi_k=element_udl_i(k); wj_k=element_udl_j(k);

    fprintf('\nElement %d (%s) Node %d->%d  L=%.4g %s:\n', ...
        k,type_names{et_k},ni_k,nj_k,L_k,L_unit);

    % ---------------------------------------------------------------
    % FIX #5: Spring force recovery now uses correctly solved U
    % (which is correct because Fix #1 ensures the spring stiffness is
    % properly assembled into K_global before solving).
    % ---------------------------------------------------------------
    if et_k==1
        if dim==1
            delta = U((nj_k-1)*dof_per_node+1) - U((ni_k-1)*dof_per_node+1);
        else
            delta = dot(dc_k, U((nj_k-1)*dof_per_node+(1:dim)) - ...
                              U((ni_k-1)*dof_per_node+(1:dim)));
        end
        spring_force = E_k * delta;   % E_k stores k for spring elements
        fprintf('  Axial deformation = %+.6e %s\n', delta, L_unit);
        fprintf('  Spring Force      = %+.6e %s\n', spring_force, F_unit);
        internal_forces(k).type='spring';
        internal_forces(k).F = spring_force;
        internal_forces(k).ni_node=ni_k; internal_forces(k).nj_node=nj_k;
        internal_forces(k).dcos=dc_k;
        internal_forces(k).L=L_k;
        continue
    end

    if et_k==2
        if dim==1, delta_bar=U((nj_k-1)*dof_per_node+1)-U((ni_k-1)*dof_per_node+1);
        else, delta_bar = dot(dc_k, U((nj_k-1)*dof_per_node+(1:dim)) - U((ni_k-1)*dof_per_node+(1:dim))); end
        f_bar=(E_k*A_k/L_k)*delta_bar;
        fprintf('  Axial Force  = %+.6e %s\n',f_bar,F_unit);
        if A_k>0, fprintf('  Axial Stress = %+.6e %s\n',f_bar/A_k,E_unit); end
        internal_forces(k).type='bar'; internal_forces(k).N=f_bar;
        internal_forces(k).ni_node=ni_k; internal_forces(k).nj_node=nj_k;
        internal_forces(k).dcos=dc_k; internal_forces(k).L=L_k;
        continue
    end

    EA_k=E_k*A_k; EI_k=E_k*I_k;
    idx_k=get_global_dofs_condensed(ni_k,nj_k,dof_per_node,rel_i_k,rel_j_k,dim,is_hybrid);
    u_g_el=U(idx_k);
    u_loc_cond=global_to_local_condensed(u_g_el,dc_k,dim,rel_i_k,rel_j_k,dof_per_node,is_hybrid);
    [K_cond_k,~]=build_condensed_elem_K(ni_k,nj_k,E_k,A_k,I_k,L_k,dc_k,...
        dim,is_hybrid,dof_per_node,3,rel_i_k,rel_j_k);
    f_int_cond=K_cond_k*u_loc_cond;

    K_full_k=beam_full_k(EA_k,EI_k,L_k,dim,is_hybrid);
    if ~isempty(fef_full_store{k})
        [f_fef_c,~]=condense_fef(fef_full_store{k},K_full_k,rel_i_k,rel_j_k,dim,is_hybrid);
        f_int_cond=f_int_cond-f_fef_c;
    elseif wi_k~=0||wj_k~=0
        f_fef_u=compute_fef_trapezoidal(wi_k,wj_k,L_k,dim,is_hybrid);
        [f_fef_c,~]=condense_fef(f_fef_u,K_full_k,rel_i_k,rel_j_k,dim,is_hybrid);
        f_int_cond=f_int_cond-f_fef_c;
    end

    [N_i,V_i,M_i,N_j,V_j,M_j]=extract_NVM(f_int_cond,rel_i_k,rel_j_k,dim,is_hybrid);
    fprintf('  N_i=%+.3e  V_i=%+.3e  M_i=%+.3e\n',N_i,V_i,M_i);
    fprintf('  N_j=%+.3e  V_j=%+.3e  M_j=%+.3e\n',N_j,V_j,M_j);

    keep_k=get_keep_dofs(rel_i_k,rel_j_k,dim,is_hybrid);
    drop_k=setdiff(1:size(K_full_k,1),keep_k);
    hinge_rotations{k}=[];
    if ~isempty(drop_k)
        K_aa=K_full_k(drop_k,drop_k); K_ab=K_full_k(drop_k,keep_k);
        f_fef_full = zeros(size(K_full_k,1),1);
        if ~isempty(fef_full_store{k}), f_fef_full=fef_full_store{k};
        elseif wi_k~=0||wj_k~=0
            f_fef_full=compute_fef_trapezoidal(wi_k,wj_k,L_k,dim,is_hybrid);
        end
        f_drop=f_fef_full(drop_k);
        if rcond(K_aa)>1e-14
            u_drop=K_aa\(f_drop-K_ab*u_loc_cond);
            hinge_rotations{k}=struct('drop_dofs',drop_k,'values',u_drop);
            for id=1:length(drop_k)
                fprintf('  Hinge DOF %d rotation: %.6e rad\n',drop_k(id),u_drop(id));
            end
        end
    end

    if A_k>0 && I_k>0 && c_val>0
        report_stress(N_i,V_i,V_j,M_i,M_j,A_k,I_k,c_val,Q_val,b_val,E_unit,L_k);
    end

    internal_forces(k).type='beam';
    internal_forces(k).N=N_i; internal_forces(k).Vi=V_i; internal_forces(k).Mi=M_i;
    internal_forces(k).Vj=V_j; internal_forces(k).Mj=M_j;
    internal_forces(k).wi=wi_k; internal_forces(k).wj=wj_k;
    internal_forces(k).patch_data=patch_data(k,:);
    internal_forces(k).L=L_k;
    internal_forces(k).ni_node=ni_k; internal_forces(k).nj_node=nj_k;
    internal_forces(k).dcos=dc_k;
end

%% ---------------------------------------------------------------
%  9. DIAGRAMS
%% ---------------------------------------------------------------
beam_ids=find(element_types==3);
if ~isempty(beam_ids)
    plot_q=safe_input_list('\nPlot SFD/BMD/Deflection? (1=Yes,0=No): ',[0,1]);
    if plot_q==1
        plot_diagrams(internal_forces, beam_ids, element_storage, nodes, ...
            U, dof_per_node, dim, L_unit, F_unit, ...
            sfd_flip, bmd_flip, hinge_rotations, release_i, release_j);
    end
end

fprintf('\n==========================================\n');
fprintf('            ANALYSIS COMPLETE            \n');
fprintf('==========================================\n');

%% ================================================================
%  LOCAL FUNCTIONS
%% ================================================================

function [K_full, n_dof] = beam_full_k(EA, EI, L, dim, is_hybrid)
    if dim == 1 && ~is_hybrid
        k = EI / L^3;
        K_full = [ 12*k,    6*k*L,  -12*k,    6*k*L;
                    6*k*L,  4*k*L^2,  -6*k*L,  2*k*L^2;
                  -12*k,   -6*k*L,   12*k,   -6*k*L;
                    6*k*L,  2*k*L^2,  -6*k*L,  4*k*L^2];
        n_dof = 4;
    elseif dim == 1 && is_hybrid
        a = EA / L;
        b = EI / L^3;
        K_full = zeros(6);
        K_full(1,1)= a; K_full(1,4)=-a;
        K_full(4,1)=-a; K_full(4,4)= a;
        K_full(2,2)= 12*b;     K_full(2,3)= 6*b*L;
        K_full(3,2)=  6*b*L;   K_full(3,3)= 4*b*L^2;
        K_full(5,2)=-12*b;     K_full(5,3)=-6*b*L;
        K_full(6,2)=  6*b*L;   K_full(6,3)= 2*b*L^2;
        K_full(2,5)=-12*b;     K_full(2,6)= 6*b*L;
        K_full(3,5)= -6*b*L;   K_full(3,6)= 2*b*L^2;
        K_full(5,5)= 12*b;     K_full(5,6)=-6*b*L;
        K_full(6,5)= -6*b*L;   K_full(6,6)= 4*b*L^2;
        n_dof = 6;
    elseif dim == 2
        a = EA / L;
        b = EI / L^3;
        K_full = zeros(6);
        K_full(1,1)= a; K_full(1,4)=-a; K_full(4,1)=-a; K_full(4,4)= a;
        K_full(2,2)= 12*b;    K_full(2,3)= 6*b*L;
        K_full(3,2)=  6*b*L;  K_full(3,3)= 4*b*L^2;
        K_full(5,2)=-12*b;    K_full(5,3)=-6*b*L;
        K_full(6,2)=  6*b*L;  K_full(6,3)= 2*b*L^2;
        K_full(2,5)=-12*b;    K_full(2,6)= 6*b*L;
        K_full(3,5)= -6*b*L;  K_full(3,6)= 2*b*L^2;
        K_full(5,5)= 12*b;    K_full(5,6)=-6*b*L;
        K_full(6,5)= -6*b*L;  K_full(6,6)= 4*b*L^2;
        n_dof = 6;
    else
        a = EA / L;
        K_full = zeros(6);
        K_full(1,1)= a; K_full(1,4)=-a;
        K_full(4,1)=-a; K_full(4,4)= a;
        n_dof = 6;
    end
end

function T = build_beam_T(dc, dim, dpn)
    if dim == 1 || dpn <= 1
        if dpn == 1, n = 2; elseif dpn == 2, n = 4; else, n = 6; end
        T = eye(n); return
    end
    if dim == 2
        cx = dc(1); cy = dc(2);
        T = zeros(6);
        T(1,1)= cx; T(1,2)= cy;
        T(2,1)=-cy; T(2,2)= cx;
        T(3,3)= 1;
        T(4,4)= cx; T(4,5)= cy;
        T(5,4)=-cy; T(5,5)= cx;
        T(6,6)= 1;
    else
        lx = dc(:)';
        if abs(lx(1)) < 0.9, ref = [1, 0, 0]; else, ref = [0, 1, 0]; end
        ly = ref - dot(ref, lx)*lx; ly = ly / norm(ly);
        lz = cross(lx, ly);
        R3 = [lx; ly; lz];
        T = zeros(6);
        T(1:3, 1:3) = R3;
        T(4:6, 4:6) = R3;
    end
end

function f = compute_fef_trapezoidal_full(w_ti, w_tj, w_ai, w_aj, L, dim, is_hybrid)
    qi = -w_ti; qj = -w_tj;
    Fv_i =  L*(7*qi + 3*qj)/20;
    Fm_i =  L^2*(3*qi + 2*qj)/60;
    Fv_j =  L*(3*qi + 7*qj)/20;
    Fm_j = -L^2*(2*qi + 3*qj)/60;
    Fa_i = L*(2*w_ai + w_aj)/6;
    Fa_j = L*(w_ai + 2*w_aj)/6;
    if dim == 1 && ~is_hybrid
        f = [Fv_i; Fm_i; Fv_j; Fm_j];
    else
        f = [Fa_i; Fv_i; Fm_i; Fa_j; Fv_j; Fm_j];
    end
end

function f = compute_fef_trapezoidal(wi, wj, L, dim, is_hybrid)
    f = compute_fef_trapezoidal_full(wi, wj, 0, 0, L, dim, is_hybrid);
end

function f = compute_fef_patch(w, a, b, L, dim, is_hybrid)
    f_b = fef_from_zero_to_x(w, b, L, dim, is_hybrid);
    f_a = fef_from_zero_to_x(w, a, L, dim, is_hybrid);
    f   = f_b - f_a;
end

function f = fef_from_zero_to_x(w, c, L, dim, is_hybrid)
    if c <= 0, f = zeros_fef(dim, is_hybrid); return, end
    c  = min(c, L);
    q  = -w;
    xi = c / L;
    I1 = c*(1 - xi^2 + 0.5*xi^3);
    I2 = c^2*(0.5 - (2/3)*xi + 0.25*xi^2);
    I3 = c*(xi^2 - 0.5*xi^3);
    I4 = c^2*(-(1/3)*xi + 0.25*xi^2);
    Fv_i = q * I1;
    Fm_i = q * I2;
    Fv_j = q * I3;
    Fm_j = q * I4;
    if dim == 1 && ~is_hybrid
        f = [Fv_i; Fm_i; Fv_j; Fm_j];
    else
        f = [0; Fv_i; Fm_i; 0; Fv_j; Fm_j];
    end
end

function f = zeros_fef(dim, is_hybrid)
    if dim == 1 && ~is_hybrid, f = zeros(4,1); else, f = zeros(6,1); end
end

function [f_cond, f_drop] = condense_fef(f_full, K_full, rel_i, rel_j, dim, is_hybrid)
    keep = get_keep_dofs(rel_i, rel_j, dim, is_hybrid);
    drop = setdiff(1:length(f_full), keep);
    if isempty(drop), f_cond = f_full; f_drop = []; return, end
    K_aa = K_full(drop,drop); K_ab = K_full(drop,keep);
    K_ba = K_full(keep,drop);
    f_a  = f_full(drop); f_b = f_full(keep);
    u_a  = K_aa \ f_a;
    f_cond = f_b - K_ba*u_a;
    f_drop = f_a;
end

function keep = get_keep_dofs(rel_i, rel_j, dim, is_hybrid)
    if nargin < 4, is_hybrid = false; end
    if dim == 1 && ~is_hybrid
        all_d = 1:4; drop = [];
        if rel_i, drop = [drop, 2]; end
        if rel_j, drop = [drop, 4]; end
    else
        all_d = 1:6; drop = [];
        if rel_i, drop = [drop, 3]; end
        if rel_j, drop = [drop, 6]; end
    end
    keep = setdiff(all_d, drop);
end

function f_g = local_to_global_condensed(f_loc, dc, dim, rel_i, rel_j, dpn, is_hybrid)
    if nargin < 7, is_hybrid = false; end
    if dim == 1, f_g = f_loc; return, end
    keep    = get_keep_dofs(rel_i, rel_j, dim, is_hybrid);
    T_full  = build_beam_T(dc, dim, dpn);
    T_cond  = T_full(keep, keep);
    f_g     = T_cond' * f_loc;
end

function u_loc = global_to_local_condensed(u_global, dc, dim, rel_i, rel_j, dpn, is_hybrid)
    if nargin < 7, is_hybrid = false; end
    if dim == 1, u_loc = u_global; return, end
    keep   = get_keep_dofs(rel_i, rel_j, dim, is_hybrid);
    T_full = build_beam_T(dc, dim, dpn);
    T_cond = T_full(keep, keep);
    u_loc  = T_cond * u_global;
end

function idx = get_global_dofs_condensed(ni, nj, dpn, rel_i, rel_j, dim, is_hybrid)
    dofs_i = (ni-1)*dpn + (1:dpn);
    dofs_j = (nj-1)*dpn + (1:dpn);
    keep_mask = true(1, 2*dpn);
    if dim == 1
        if dpn == 2
            if rel_i, keep_mask(2)     = false; end
            if rel_j, keep_mask(dpn+2) = false; end
        else
            if rel_i, keep_mask(3)     = false; end
            if rel_j, keep_mask(dpn+3) = false; end
        end
    elseif dim == 2
        if rel_i, keep_mask(3)     = false; end
        if rel_j, keep_mask(dpn+3) = false; end
    end
    all_global = [dofs_i, dofs_j];
    idx = all_global(keep_mask);
end

% =================================================================
% FIX #1 & #2: build_condensed_elem_K now has a dedicated et==1
% (spring element) branch.
%
% Previously, spring elements fell through to the beam/bar path with
% A=0 and I=0, producing a zero stiffness contribution and falsely
% coupling all dpn DOFs at both end-nodes.
%
% Now:
%   dim==1  -> 1-DOF spring connecting DOF 1 of each node
%   dim==2  -> 4-DOF projection matrix (u,v of each node)
%   dim==3  -> 6-DOF projection matrix (u,v,w of each node)
%
% The returned idx contains ONLY the translational DOFs that the
% spring actually connects, eliminating the false rotation coupling.
% =================================================================
function [K_loc, idx] = build_condensed_elem_K(ni, nj, E, A, I, L, dc, ...
    dim, is_hybrid, dpn, et, rel_i, rel_j)

    if et == 1
        % Spring element: stiffness k is stored in E (A and I are zero)
        k_sp = E;

        if dim == 1
            % In 1D, spring connects the first translational DOF
            idx   = [(ni-1)*dpn+1, (nj-1)*dpn+1];
            K_loc = k_sp * [1, -1; -1, 1];

        elseif dim == 2
            % Project spring stiffness along its axis into global u,v DOFs
            cx = dc(1); cy = dc(2);
            % 4x4 global stiffness: [u_i, v_i, u_j, v_j]
            K_loc = k_sp * [ cx*cx,  cx*cy, -cx*cx, -cx*cy;
                              cx*cy,  cy*cy, -cx*cy, -cy*cy;
                             -cx*cx, -cx*cy,  cx*cx,  cx*cy;
                             -cx*cy, -cy*cy,  cx*cy,  cy*cy];
            % Only translational DOFs (1,2) at each node; skip rotation (3)
            idx = [(ni-1)*dpn+1, (ni-1)*dpn+2, ...
                   (nj-1)*dpn+1, (nj-1)*dpn+2];

        else  % dim == 3
            cx = dc(1); cy = dc(2); cz = dc(3);
            % 6x6 global stiffness: [u_i,v_i,w_i, u_j,v_j,w_j]
            d = [cx; cy; cz];
            dd = d * d';
            K_loc = k_sp * [dd, -dd; -dd, dd];
            idx = [(ni-1)*dpn+(1:3), (nj-1)*dpn+(1:3)];
        end
        return
    end

    % --- Bar and Beam elements (unchanged logic) ---
    [K_full, ~] = beam_full_k(E*A, E*I, L, dim, is_hybrid);
    keep = get_keep_dofs(rel_i, rel_j, dim, is_hybrid);
    drop = setdiff(1:size(K_full,1), keep);
    if isempty(drop)
        K_cond = K_full;
    else
        K_aa = K_full(drop,drop); K_ab = K_full(drop,keep);
        K_ba = K_full(keep,drop); K_bb = K_full(keep,keep);
        K_cond = K_bb - K_ba*(K_aa\K_ab);
    end

    if dim == 1
        K_loc = K_cond;
    else
        T_full = build_beam_T(dc, dim, dpn);
        T_cond = T_full(keep, keep);
        K_loc  = T_cond' * K_cond * T_cond;
    end
    idx = get_global_dofs_condensed(ni, nj, dpn, rel_i, rel_j, dim, is_hybrid);
end

function [K_out, cdofs_out] = stability_audit_svd(K_in, cdofs_in, total_dof)
    K_out = K_in; cdofs_out = cdofs_in;
    while true
        free = setdiff(1:total_dof, cdofs_out);
        if isempty(free), fprintf('All DOFs constrained.\n'); return, end
        K_ff = full(K_in(free,free)); K_ff = 0.5*(K_ff + K_ff');
        sv     = svd(K_ff); sv_max = max(sv);
        diag_K = abs(diag(K_in)); diag_K = diag_K(diag_K>0);
        k_ratio = 1;
        if ~isempty(diag_K), k_ratio = max(diag_K)/min(diag_K); end
        tol_sv = max(sqrt(k_ratio)*eps*sv_max, 1e-10*sv_max);
        if sv_max < eps, rank_est = 0;
        else, rank_est = full(sum(sv > tol_sv)); end
        rank_needed = length(free);
        fprintf('\n--- Stability audit ---\n');
        fprintf('Free DOFs: %d | Rank: %d\n', rank_needed, rank_est);
        if rank_est >= rank_needed
            fprintf('STATUS: PASS\n'); break
        end
        def = rank_needed - rank_est;
        fprintf('!!! FAIL: %d rigid body mode(s). Free DOFs: [%s]\n', def, num2str(free));
        fprintf('    Add %d constraint(s) to eliminate rigid body motion.\n', def);
        added = false;
        while ~added
            raw   = input(sprintf('    DOF(s) to fix (1-%d, space-separated): ',total_dof),'s');
            new_d = sscanf(strtrim(raw),'%f')';
            new_d = new_d(new_d>=1 & new_d<=total_dof & new_d==floor(new_d));
            new_d = setdiff(new_d, cdofs_out);
            if isempty(new_d)
                fprintf('    No valid new DOFs entered. Try again.\n');
            else
                cdofs_out = unique([cdofs_out, new_d]);
                fprintf('    Added constraints: [%s]. Re-checking...\n', num2str(new_d));
                added = true;
            end
        end
    end
    free2 = setdiff(1:total_dof, cdofs_out);
    if ~isempty(free2)
        K_ff2 = full(K_in(free2,free2)); K_ff2 = 0.5*(K_ff2+K_ff2');
        rc = rcond(K_ff2);
        if rc < 1e-15, fprintf('Condition: effectively singular.\n');
        else
            ck = 1/rc;
            if ck > 1e12,    fprintf('Condition: %.4e  WARNING ill-conditioned\n', ck);
            elseif ck > 1e6, fprintf('Condition: %.4e  CAUTION\n', ck);
            else,            fprintf('Condition: %.4e  PASS\n', ck); end
        end
    end
end

% =================================================================
% FIX #3: apply_hybrid_fictitious has been REMOVED.
% rebuild_K no longer calls it.  Unstabilised DOFs in hybrid models
% are caught by stability_audit_svd, which asks the user to add the
% missing constraints explicitly instead of silently injecting a
% penalty stiffness that corrupts rotations and moments.
% =================================================================
function [K_g, K_struct, K_orig, nodes_used] = rebuild_K(es, nodes, dim, is_hybrid, ...
    dpn, total_dof, ne, spring_storage, element_types, num_nodes, ...
    release_i, release_j, n_inclined, inc_nodes, inc_angles)

    tri_i = []; tri_j = []; tri_v = [];
    nodes_used = false(num_nodes, 1);

    for k = 1:ne
        ni = es(k,2); nj = es(k,3);
        if ni == 0 || nj == 0, continue, end
        E_v = es(k,4); A_v = es(k,5); I_v = es(k,6);
        vec = nodes(nj,:) - nodes(ni,:); L = norm(vec);
        if L < 1e-10, continue, end
        dc = vec / L;
        % FIX #1 applied here too: spring elements get correct K
        [K_loc, idx] = build_condensed_elem_K(ni, nj, E_v, A_v, I_v, L, dc, ...
            dim, is_hybrid, dpn, es(k,7), release_i(k), release_j(k));
        [rr, cc] = ndgrid(idx, idx);
        tri_i = [tri_i; rr(:)];
        tri_j = [tri_j; cc(:)];
        tri_v = [tri_v; K_loc(:)];
        nodes_used([ni,nj]) = true;
    end

    K_g      = sparse(tri_i, tri_j, tri_v, total_dof, total_dof);
    K_struct = K_g;   % K_struct includes spring element stiffness (Fix #1)
    K_orig   = K_g;   % No fictitious stiffness added (Fix #3)

    % Add spring supports (boundary stiffness — not in K_struct)
    for s = 1:size(spring_storage,1)
        sp_node = spring_storage(s,1); sp_dir = spring_storage(s,2); sp_k = spring_storage(s,3);
        dof_idx = (sp_node-1)*dpn + sp_dir;
        K_g(dof_idx,dof_idx) = K_g(dof_idx,dof_idx) + sp_k;
    end

    if n_inclined > 0
        T_inc = eye(total_dof);
        for ic = 1:n_inclined
            inc_node = inc_nodes(ic);
            theta    = deg2rad(inc_angles(ic));
            ci_r = cos(theta); si_r = sin(theta);
            d1 = (inc_node-1)*dpn+1; d2 = (inc_node-1)*dpn+2;
            T_inc(d1,d1)= ci_r; T_inc(d1,d2)=-si_r;
            T_inc(d2,d1)= si_r; T_inc(d2,d2)= ci_r;
        end
        T_sp = sparse(T_inc);
        K_g      = T_sp * K_g      * T_sp';
        K_struct = T_sp * K_struct * T_sp';
        K_orig   = T_sp * K_orig   * T_sp';
    end
end

function plot_diagrams(ifo, beam_ids, es, nodes, U, dpn, dim, ...
    L_unit, F_unit, sfd_flip, bmd_flip, hinge_rotations, release_i, release_j)

    n_pts = 201;
    for kid = 1:length(beam_ids)
        k = beam_ids(kid);
        if ~isfield(ifo(k),'Vi'), continue, end

        Vi_fea = ifo(k).Vi; Mi_fea = ifo(k).Mi;
        Vj_fea = ifo(k).Vj; Mj_fea = ifo(k).Mj;
        wi = ifo(k).wi;     wj = ifo(k).wj;
        L  = ifo(k).L;
        pd = ifo(k).patch_data;
        is_patch = pd(4) == 1;
        a_p = pd(1); b_p = pd(2); w_p = pd(3);

        V0 = Vi_fea; M0 = Mi_fea;
        wi_b = -wi; wj_b = -wj;

        xi = linspace(0, L, n_pts);
        V  = zeros(1, n_pts);
        M  = zeros(1, n_pts);

        if is_patch
            w_down = -w_p;
            for ip = 1:n_pts
                x = xi(ip);
                if x <= a_p
                    V(ip) = V0;
                    M(ip) = M0 + V0*x;
                elseif x <= b_p
                    dx    = x - a_p;
                    V(ip) = V0 - w_down*dx;
                    M(ip) = M0 + V0*x - 0.5*w_down*dx^2;
                else
                    dx_full = b_p - a_p;
                    V_bp    = V0 - w_down*dx_full;
                    M_bp    = M0 + V0*b_p - 0.5*w_down*dx_full^2;
                    dx_r    = x - b_p;
                    V(ip)   = V_bp;
                    M(ip)   = M_bp + V_bp*dx_r;
                end
            end
        else
            w_slope = (wj_b - wi_b) / L;
            for ip = 1:n_pts
                x    = xi(ip);
                V(ip) = V0 - wi_b*x - 0.5*w_slope*x^2;
                M(ip) = M0 + V0*x - 0.5*wi_b*x^2 - (1/6)*w_slope*x^3;
            end
        end

        ref_V = max(abs([V, Vj_fea])) + 1e-10;
        ref_M = max(abs([M, Mj_fea])) + 1e-10;
        if abs(V(end) + Vj_fea) / ref_V > 1e-4
            fprintf('  [WARN] El %d SFD closure err=%.3e\n', k, abs(V(end)+Vj_fea)/ref_V);
        end
        if abs(M(end) - Mj_fea) / ref_M > 1e-4
            fprintf('  [WARN] El %d BMD closure err=%.3e\n', k, abs(M(end)-Mj_fea)/ref_M);
        end

        if sfd_flip, V = -V; end
        if bmd_flip, M = -M; end

        fig_base = 100*kid;
        figure(fig_base+1); clf; hold on; grid on;
        fill([xi,fliplr(xi)],[V,zeros(1,n_pts)],[0.8 0.9 1.0],'FaceAlpha',0.5,'EdgeColor','none');
        plot(xi, V, 'b-', 'LineWidth', 1.5);
        plot([0,L], [0,0], 'k--');
        if is_patch, xline(a_p,'r:'); xline(b_p,'r:'); end
        xlabel(sprintf('x (%s)',L_unit)); ylabel(sprintf('V (%s)',F_unit));
        title(sprintf('SFD — Element %d (Node %d->%d)',k,ifo(k).ni_node,ifo(k).nj_node));
        hold off;

        figure(fig_base+2); clf; hold on; grid on;
        fill([xi,fliplr(xi)],[-M,zeros(1,n_pts)],[1.0 0.85 0.85],'FaceAlpha',0.5,'EdgeColor','none');
        plot(xi, -M, 'r-', 'LineWidth', 1.5);
        plot([0,L], [0,0], 'k--');
        xlabel(sprintf('x (%s)',L_unit));
        ylabel(sprintf('M (%s.%s) [tension-side down]',F_unit,L_unit));
        title(sprintf('BMD — Element %d (Node %d->%d)',k,ifo(k).ni_node,ifo(k).nj_node));
        hold off;
        fprintf('  El %d: SFD->Fig%d  BMD->Fig%d\n', k, fig_base+1, fig_base+2);
    end

    % Deflected shape
    figure(200); clf; hold on; grid on; axis equal;
    title('Deflected Shape');
    xlabel(sprintf('x (%s)',L_unit)); ylabel(sprintf('y (%s)',L_unit));

    max_d = max(abs(U) + eps);
    if dim >= 2
        bbox = max(max(nodes,[],1) - min(nodes,[],1)) + eps;
        sf   = 0.10 * bbox / max_d;
        ne_p = size(es, 1);
        for k = 1:ne_p
            ni_p = es(k,2); nj_p = es(k,3);
            et_k = es(k,7);
            xi_u = nodes(ni_p,:); xj_u = nodes(nj_p,:);
            L_p  = norm(xj_u - xi_u);
            plot([xi_u(1),xj_u(1)],[xi_u(2),xj_u(2)],'k--','LineWidth',0.8);

            if et_k==3 && dpn>=3 && L_p>1e-10
                if ~isfield(ifo(k),'dcos'), continue, end
                dc_k = ifo(k).dcos;
                cx = dc_k(1); cy = dc_k(2);
                rel_i_k = release_i(k); rel_j_k = release_j(k);
                u_i_g = U((ni_p-1)*dpn+(1:dpn));
                u_j_g = U((nj_p-1)*dpn+(1:dpn));
                ui_a =  cx*u_i_g(1) + cy*u_i_g(2);
                ui_v = -cy*u_i_g(1) + cx*u_i_g(2);
                uj_a =  cx*u_j_g(1) + cy*u_j_g(2);
                uj_v = -cy*u_j_g(1) + cx*u_j_g(2);
                thi  = u_i_g(3);
                thj  = u_j_g(3);

                if rel_i_k && ~isempty(hinge_rotations{k}) && ~isempty(hinge_rotations{k}.values)
                    hr  = hinge_rotations{k};
                    pos = find(hr.drop_dofs==3, 1);
                    if ~isempty(pos), thi = hr.values(pos); end
                end
                if rel_j_k && ~isempty(hinge_rotations{k}) && ~isempty(hinge_rotations{k}.values)
                    hr  = hinge_rotations{k};
                    pos = find(hr.drop_dofs==6, 1);
                    if ~isempty(pos), thj = hr.values(pos); end
                end

                n_seg = 51; xL = linspace(0, L_p, n_seg);
                x_def = zeros(1, n_seg); y_def = zeros(1, n_seg);
                for ip = 1:n_seg
                    xi_n  = xL(ip)/L_p;
                    u_ax  = (1-xi_n)*ui_a + xi_n*uj_a;
                    H1    = 1-3*xi_n^2+2*xi_n^3; H2 = L_p*(xi_n-2*xi_n^2+xi_n^3);
                    H3    = 3*xi_n^2-2*xi_n^3;   H4 = L_p*(-xi_n^2+xi_n^3);
                    u_tr  = H1*ui_v + H2*thi + H3*uj_v + H4*thj;
                    x_def(ip) = xi_u(1) + xL(ip)*cx - cy*sf*u_tr + cx*sf*u_ax;
                    y_def(ip) = xi_u(2) + xL(ip)*cy + cx*sf*u_tr + cy*sf*u_ax;
                end
                plot(x_def, y_def, 'b-', 'LineWidth', 1.5);
            else
                ui2 = U((ni_p-1)*dpn+(1:min(2,dpn)));
                uj2 = U((nj_p-1)*dpn+(1:min(2,dpn)));
                if length(ui2)<2, ui2=[ui2;0]; uj2=[uj2;0]; end
                plot([xi_u(1)+sf*ui2(1), xj_u(1)+sf*uj2(1)], ...
                     [xi_u(2)+sf*ui2(2), xj_u(2)+sf*uj2(2)],'b-','LineWidth',1.5);
            end
        end
        legend({'Original','Deformed'},'Location','best');
        fprintf('  Deflected shape -> Fig 200 (scale x%.3g)\n', sf);
    else
        all_xs = []; all_vs = [];
        for kid = 1:length(beam_ids)
            k = beam_ids(kid);
            if ~isfield(ifo(k),'Vi'), continue, end
            ni_p = es(k,2); nj_p = es(k,3); L_p = ifo(k).L;
            xi_g = nodes(ni_p,1); xj_g = nodes(nj_p,1);
            xL   = linspace(0, L_p, 51); xg = linspace(xi_g, xj_g, 51);
            if dpn == 2
                vi_l = U((ni_p-1)*dpn+1); th_i = U((ni_p-1)*dpn+2);
                vj_l = U((nj_p-1)*dpn+1); th_j = U((nj_p-1)*dpn+2);
            else
                vi_l = U((ni_p-1)*dpn+2); th_i = U((ni_p-1)*dpn+3);
                vj_l = U((nj_p-1)*dpn+2); th_j = U((nj_p-1)*dpn+3);
            end
            rel_i_k = release_i(k); rel_j_k = release_j(k);
            if rel_i_k && ~isempty(hinge_rotations{k}) && ~isempty(hinge_rotations{k}.values)
                hr  = hinge_rotations{k};
                pos = find(hr.drop_dofs==2, 1);
                if ~isempty(pos), th_i = hr.values(pos); end
            end
            if rel_j_k && ~isempty(hinge_rotations{k}) && ~isempty(hinge_rotations{k}.values)
                hr  = hinge_rotations{k};
                pos = find(hr.drop_dofs==4, 1);
                if ~isempty(pos), th_j = hr.values(pos); end
            end
            vs = zeros(1,51);
            for ip = 1:51
                xi_n  = xL(ip)/L_p;
                H1    = 1-3*xi_n^2+2*xi_n^3; H2 = L_p*(xi_n-2*xi_n^2+xi_n^3);
                H3    = 3*xi_n^2-2*xi_n^3;   H4 = L_p*(-xi_n^2+xi_n^3);
                vs(ip) = H1*vi_l + H2*th_i + H3*vj_l + H4*th_j;
            end
            all_xs = [all_xs, xg]; all_vs = [all_vs, vs];
        end
        if ~isempty(all_xs)
            mv = max(abs(all_vs)) + eps; bb = max(nodes(:,1)) - min(nodes(:,1)) + eps;
            sf = 0.1*bb/mv;
            [sx, si] = sort(all_xs);
            plot(sx, zeros(size(sx)), 'k--');
            plot(sx, sf*all_vs(si), 'b-', 'LineWidth', 1.5);
            legend({'Undeformed','Deformed'},'Location','best');
            fprintf('  Deflected shape -> Fig 200 (scale x%.3g)\n', sf);
        end
    end
    hold off;
end

function [N_i,V_i,M_i,N_j,V_j,M_j] = extract_NVM(f_cond, rel_i, rel_j, dim, is_hybrid)
    if nargin < 5, is_hybrid = false; end
    N_i=0; V_i=0; M_i=0; N_j=0; V_j=0; M_j=0;
    keep = get_keep_dofs(rel_i, rel_j, dim, is_hybrid);
    n_k  = length(keep);
    pos  = @(d) find(keep==d, 1);
    if dim == 1 && ~is_hybrid
        p = pos(1); if ~isempty(p) && p<=n_k, V_i = f_cond(p); end
        p = pos(2); if ~isempty(p) && p<=n_k, M_i = f_cond(p); end
        p = pos(3); if ~isempty(p) && p<=n_k, V_j = f_cond(p); end
        p = pos(4); if ~isempty(p) && p<=n_k, M_j = f_cond(p); end
    else
        p = pos(1); if ~isempty(p) && p<=n_k, N_i = f_cond(p); end
        p = pos(2); if ~isempty(p) && p<=n_k, V_i = f_cond(p); end
        p = pos(3); if ~isempty(p) && p<=n_k, M_i = f_cond(p); end
        p = pos(4); if ~isempty(p) && p<=n_k, N_j = f_cond(p); end
        p = pos(5); if ~isempty(p) && p<=n_k, V_j = f_cond(p); end
        p = pos(6); if ~isempty(p) && p<=n_k, M_j = f_cond(p); end
    end
end

function [U, ok] = solve_system(K, F, cdofs, total_dof, inc_built, T_inc)
    U = zeros(total_dof,1); ok = true;
    free = setdiff(1:total_dof, cdofs);
    if isempty(free), ok = false; return, end
    try
        U_f = K(free,free) \ F(free);
        if any(isnan(U_f)) || any(isinf(U_f)), ok = false; return, end
        
        if inc_built
            % Only map solved values to free slots, then un-rotate
            U_temp = zeros(total_dof, 1);
            U_temp(free) = U_f;
            U = T_inc' * U_temp; 
        else
            U(free) = U_f;
        end
    catch ME
        fprintf('SOLVE ERROR: %s\n', ME.message); ok = false;
    end
end

function report_stress(N, Vi, Vj, Mi, Mj, A, I_v, c, Q_v, b_v, su, L_el)
    sa = N / A;
    [~,idx]  = max(abs([Mi,Mj])); M_max = [Mi,Mj]; M_max = M_max(idx);
    [~,idx2] = max(abs([Vi,Vj])); V_max = [Vi,Vj]; V_max = V_max(idx2);
    sb = M_max * c / I_v;
    fprintf('  sigma_axial   = %+.4e %s\n', sa, su);
    fprintf('  sigma_bending = %+.4e %s\n', sb, su);
    fprintf('  sigma_top     = %+.4e %s\n', sa+sb, su);
    fprintf('  sigma_bottom  = %+.4e %s\n', sa-sb, su);
    fprintf('  |sigma_max|   = %+.4e %s\n', max(abs([sa+sb, sa-sb])), su);
    if Q_v > 0 && b_v > 0
        tau   = abs(V_max)*Q_v / (I_v*b_v);
        vm_na = sqrt(sa^2 + 3*tau^2);
        fprintf('  tau_max(NA)   = %+.4e %s\n', tau, su);
        fprintf('  VM(NA)        = %+.4e %s  [sqrt(sa^2+3*tau^2)]\n', vm_na, su);
        if 2*c/max(L_el,1e-10) > 0.2
            fprintf('  NOTE: h/L>0.2 — deep beam, Timoshenko advised.\n');
        end
    end
end

function [E_v,A_v,I_v,c_v,Q_v,b_v,et,ok,rel_i,rel_j] = ...
        input_element_props(dim, is_hybrid, el_choice, L, ...
                            L_unit, E_unit, A_unit, I_unit, F_unit)
    ok=false; E_v=0; A_v=0; I_v=0; c_v=0; Q_v=0; b_v=0; et=1; rel_i=0; rel_j=0;

    if is_hybrid
        et = safe_input_list('  Type (1=Spring,2=Bar,3=Beam): ',[1,2,3]);
    else
        et = el_choice;
    end

    if et == 1
        E_v = safe_input_positive(sprintf('  Spring k (%s/%s): ',F_unit,L_unit));
        ok = true; return
    end

    E_v = safe_input_positive(sprintf('  E (%s): ',E_unit));

    if et == 2
        A_v = safe_input_positive(sprintf('  Area A (%s): ',A_unit));
    end

    if et == 3
        fprintf('  --- Cross-Section Input ---\n');
        fprintf('  1. Direct Input (A, I, c, Q, b_NA)\n');
        fprintf('  2. Standard Shape Library\n');
        in_type = safe_input_list('  Selection (1/2): ', [1,2]);

        if in_type == 1
            A_v   = safe_input_positive(sprintf('  A (%s): ',A_unit));
            I_v   = safe_input_positive(sprintf('  I (%s): ',I_unit));
            c_v   = safe_input_positive(sprintf('  c (distance to extreme fibre, %s): ', L_unit));
            Q_v   = safe_input_positive(sprintf('  Q (first moment of area at NA, %s^3): ', L_unit));
            b_v   = safe_input_positive(sprintf('  b_NA (section width at NA, %s): ', L_unit));
        else
            [A_v, I_v, c_v, Q_v, b_v] = library_shape_input(L_unit);
        end

        rel_i = safe_input_list('  Moment release at Node i? (1=Yes,0=No): ',[0,1]);
        rel_j = safe_input_list('  Moment release at Node j? (1=Yes,0=No): ',[0,1]);
    end
    ok = true;
end

function [A, I, c, Q, b_NA] = library_shape_input(L_unit)
    fprintf('\n  --- Shape Library (Strong Axis Bending) ---\n');
    fprintf('  1. Solid Circle        6. Hollow Rectangle\n');
    fprintf('  2. Hollow Circle       7. I-Section (Symmetric)\n');
    fprintf('  3. Solid Square        8. C-Section (Channel)\n');
    fprintf('  4. Hollow Square       9. L-Section (Equal Angle)\n');
    fprintf('  5. Solid Rectangle\n');

    shape = safe_input_list('  Select shape (1-9): ', 1:9);

    switch shape
        case 1
            d = safe_input_positive(sprintf('  Diameter (%s): ', L_unit));
            r = d/2; A = pi*r^2; I = pi*r^4/4; c = r;
            Q = 2*r^3/3; b_NA = d;
        case 2
            do = safe_input_positive(sprintf('  Outer Diameter (%s): ', L_unit));
            di = safe_input_positive(sprintf('  Inner Diameter (%s): ', L_unit));
            ro=do/2; ri=di/2; A=pi*(ro^2-ri^2); I=pi*(ro^4-ri^4)/4;
            c=ro; Q=2*(ro^3-ri^3)/3; b_NA=do-di;
        case 3
            a = safe_input_positive(sprintf('  Side length (%s): ', L_unit));
            A=a^2; I=a^4/12; c=a/2; Q=a^3/8; b_NA=a;
        case 4
            ao=safe_input_positive(sprintf('  Outer side length (%s): ', L_unit));
            ai=safe_input_positive(sprintf('  Inner side length (%s): ', L_unit));
            A=ao^2-ai^2; I=(ao^4-ai^4)/12; c=ao/2;
            Q=(ao^3-ai^3)/8; b_NA=ao-ai;
        case 5
            b=safe_input_positive(sprintf('  Width (%s): ', L_unit));
            h=safe_input_positive(sprintf('  Height (%s): ', L_unit));
            A=b*h; I=b*h^3/12; c=h/2; Q=b*h^2/8; b_NA=b;
        case 6
            bo=safe_input_positive(sprintf('  Outer width (%s): ', L_unit));
            ho=safe_input_positive(sprintf('  Outer height (%s): ', L_unit));
            bi=safe_input_positive(sprintf('  Inner width (%s): ', L_unit));
            hi=safe_input_positive(sprintf('  Inner height (%s): ', L_unit));
            A=bo*ho-bi*hi; I=(bo*ho^3-bi*hi^3)/12; c=ho/2;
            Q=(bo*ho^2-bi*hi^2)/8; b_NA=bo-bi;
        case 7
            bf=safe_input_positive(sprintf('  Flange width (%s): ', L_unit));
            tf=safe_input_positive(sprintf('  Flange thickness (%s): ', L_unit));
            hw=safe_input_positive(sprintf('  Web height (between flanges) (%s): ', L_unit));
            tw=safe_input_positive(sprintf('  Web thickness (%s): ', L_unit));
            H=hw+2*tf; A=2*bf*tf+hw*tw;
            I=bf*H^3/12-(bf-tw)*hw^3/12; c=H/2; b_NA=tw;
            Q=bf*tf*(hw+tf)/2+tw*hw^2/8;
        case 8
            bf=safe_input_positive(sprintf('  Flange width (%s): ', L_unit));
            tf=safe_input_positive(sprintf('  Flange thickness (%s): ', L_unit));
            hw=safe_input_positive(sprintf('  Web height (between flanges) (%s): ', L_unit));
            tw=safe_input_positive(sprintf('  Web thickness (%s): ', L_unit));
            H=hw+2*tf; A=2*bf*tf+hw*tw;
            I=bf*H^3/12-(bf-tw)*hw^3/12; c=H/2; b_NA=tw;
            Q=bf*tf*(hw+tf)/2+tw*hw^2/8;
        case 9
            fprintf('  [NOTE] Properties about geometric X-Y axes, not principal axes.\n');
            L_leg=safe_input_positive(sprintf('  Leg length (%s): ', L_unit));
            t=safe_input_positive(sprintf('  Thickness (%s): ', L_unit));
            A=2*L_leg*t-t^2;
            y_bar=(t*L_leg*(L_leg/2)+(L_leg-t)*t*(t/2))/A;
            I_x1=(t*L_leg^3)/12+(L_leg*t)*(L_leg/2-y_bar)^2;
            I_x2=((L_leg-t)*t^3)/12+((L_leg-t)*t)*(y_bar-t/2)^2;
            I=I_x1+I_x2; c=max(y_bar,L_leg-y_bar);
            b_NA=t; Q=t*(L_leg-y_bar)^2/2;
    end
    fprintf('  [Calculated] A=%.4g  I=%.4g  c=%.4g\n', A, I, c);
end

function labels = build_dof_labels(dpn, dim)
    if dim == 1
        if dpn == 1,     labels = {'u'};
        elseif dpn == 2, labels = {'v','theta'};
        else,            labels = {'u','v','theta'}; end
    elseif dim == 2
        if dpn == 2, labels = {'u','v'};
        else,        labels = {'u','v','theta'}; end
    else
        labels = {'u','v','w'};
    end
end

function [L_u,E_u,A_u,I_u,F_u,U_u] = unit_strings(uc)
    switch uc
        case 1, L_u='m';  E_u='Pa';  A_u='m^2'; I_u='m^4'; F_u='N';  U_u='m';
        case 2, L_u='mm'; E_u='MPa'; A_u='mm^2';I_u='mm^4';F_u='N';  U_u='mm';
        case 3, L_u='in'; E_u='psi'; A_u='in^2';I_u='in^4';F_u='lb'; U_u='in';
    end
end

function s = choose_str(cond, a, b)
    if cond, s = a; else, s = b; end
end

function print_element_summary(es, et, tn, ne, rel_i, rel_j, F_unit, L_unit, E_unit, A_unit, I_unit)
    fprintf('\n--- Element summary ---\n');
    for k = 1:ne
        if es(k,2) == 0, continue, end
        fprintf('  El%d: %d->%d  %s  ', k, es(k,2), es(k,3), tn{et(k)});
        if et(k) == 1
            fprintf('k (%s/%s)=%.3e\n', F_unit, L_unit, es(k,4));
        elseif et(k) == 2
            fprintf('E (%s)=%.3e  A (%s)=%.3e\n', E_unit, es(k,4), A_unit, es(k,5));
        elseif et(k) == 3
            fprintf('E (%s)=%.3e  A (%s)=%.3e  I (%s)=%.3e  rel=(%d,%d)\n', ...
                E_unit, es(k,4), A_unit, es(k,5), I_unit, es(k,6), rel_i(k), rel_j(k));
        end
    end
end

function val = safe_input_int(prompt, lo, hi)
    val = NaN;
    while isnan(val) || val<lo || val>hi || val~=floor(val)
        raw = input(prompt,'s'); val = str2double(strtrim(raw));
        if isnan(val)||val<lo||val>hi||val~=floor(val)
            fprintf('  Integer %d-%d required.\n',lo,hi); val = NaN; end
    end
end

function val = safe_input_nonneg_int(prompt, lo, hi)
    val = NaN;
    while isnan(val) || val<lo || val>hi || val~=floor(val)
        raw = input(prompt,'s'); val = str2double(strtrim(raw));
        if isnan(val)||val<lo||val>hi||val~=floor(val)
            fprintf('  Whole number %d-%d required.\n',lo,hi); val = NaN; end
    end
end

function val = safe_input_scalar(prompt)
    val = NaN;
    while isnan(val)
        raw = input(prompt,'s'); val = str2double(strtrim(raw));
        if isnan(val), fprintf('  Numeric value required.\n'); end
    end
end

function val = safe_input_list(prompt, allowed)
    val = NaN;
    while ~ismember(val, allowed)
        raw = input(prompt,'s'); val = str2double(strtrim(raw));
        if ~ismember(val,allowed)
            fprintf('  Allowed values: %s\n',num2str(allowed)); val = NaN; end
    end
end

function val = safe_input_positive(prompt)
    val = -1;
    while val <= 0 || isnan(val)
        raw = input(prompt,'s'); val = str2double(strtrim(raw));
        if isnan(val)||val<=0, fprintf('  Must be > 0.\n'); val = -1; end
    end
end

function vec = safe_input_vector(prompt, n)
    vec = [];
    while length(vec) ~= n
        raw = input(prompt,'s'); vec = sscanf(strtrim(raw),'%f')';
        if length(vec)~=n, fprintf('  Need %d value(s).\n',n); end
    end
end