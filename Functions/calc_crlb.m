function crlb = calc_crlb(params,T1,T2,M0)
    % Initialize spins
    M = repmat([0; 0; M0],1,params.niso)/params.niso;
    
    % Spoiling
    spoil = zeros(3,3,params.niso);
    temp = linspace(0,2*pi,params.niso);
    for j = 1:params.niso; spoil(:,:,j) = rot_xyz(temp(j),'z'); end

    % Relaxation matrices @t=TE
    [Ate,~] = relax(params.TE,T1,T2);

    % IR-Prep
    invmat = rot_xyz(pi,'x');
    [Ati,Bti] = relax(params.TI,T1,T2);
    
    % CRB state space prep
    dm_dt1 = zeros(size(M));
    dm_dt2 = zeros(size(M));
    dm_dm0 = zeros(size(M));
    dm_dm0(3,:) = 1/params.niso;

    fim = zeros(3,3);

    P = [1 0 0;
         0 1 0];
    
    % Simulation Start
    for iter = 1:params.niter
        % Applicaiton of IR-Prep
        if iter==1
            for iso = 1:params.niso
                dm_dt1(:,iso) = dra_dt1(params.TI,T1)*invmat*M(:,iso) + Ati*invmat*dm_dt1(:,iso) + M0/params.niso*drb_dt1(params.TI,T1);
                dm_dt2(:,iso) = dr_dt2(params.TI,T2)*invmat*M(:,iso) + Ati*invmat*dm_dt2(:,iso);
                dm_dm0(:,iso) = Ati*invmat*dm_dm0(:,iso) + 1/params.niso*Bti; 
            end
            M = Ati*invmat*M + M0/params.niso*Bti;
        end
        
        % Excitaiton Matrix
        exmat = excite(params.fa(iter),params.ph(iter));
        
        % Initialize signal gradients
        dmxy_dt1 = zeros(2,1);
        dmxy_dt2 = zeros(2,1);
        dmxy_dm0 = zeros(2,1);
        
        % Calculate gradients for signal components (xy only)
        for iso = 1:params.niso
            dmxy_dt1 = dmxy_dt1 + P*Ate*exmat*dm_dt1(:,iso);
            dmxy_dt2 = dmxy_dt2 + P*dr_dt2(params.TE,T2)*exmat*M(:,iso) + P*Ate*exmat*dm_dt2(:,iso);
            dmxy_dm0 = dmxy_dm0 + P*Ate*exmat*dm_dm0(:,iso);
        end

        % Calcualte Jacobian
        J = cat(2,dmxy_dt1,dmxy_dt2,dmxy_dm0);

        % Update FIM
        fim = fim + J'*J;

        % Update Magnetization and Derivatives
        [Atr,Btr] = relax(params.TR(iter),T1,T2);
        for iso = 1:params.niso
            dm_dt1(:,iso) = spoil(:,:,iso)*dra_dt1(params.TR(iter),T1)*exmat*M(:,iso) + spoil(:,:,iso)*Atr*exmat*dm_dt1(:,iso) + M0/params.niso*drb_dt1(params.TR(iter),T1);
            dm_dt2(:,iso) = spoil(:,:,iso)*dr_dt2(params.TR(iter),T2)*exmat*M(:,iso) + spoil(:,:,iso)*Atr*exmat*dm_dt2(:,iso);
            dm_dm0(:,iso) = spoil(:,:,iso)*Atr*exmat*dm_dm0(:,iso) + 1/params.niso*Btr;

            M(:,iso) = spoil(:,:,iso)*Atr*exmat*M(:,iso) + M0/params.niso*Btr;
        end
    end
    crlb = inv(fim);
end