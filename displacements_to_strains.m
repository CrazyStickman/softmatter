function displacements_to_strains(PATH_DISPLACEMENTS,param)
% Converts from the displacements d().r format to strains
% --------------------------------------------- Dominic Gerber, 2022
% Options
if ~exist('param','var');      param = struct(); end
if ~isfield(param,'do_debug'); param.do_debug =  true; end
if ~isfield(param,'do_talk');  param.do_talk = true; end
if ~isfield(param,'do_show');  param.do_show = true; end
if ~isfield(param,'do_save');  param.do_save = true; end %
if ~isfield(param,'do_waitbar');  param.do_waitbar = true; end
if isunix; param.do_waitbar = false; param.do_show = false; end
%% Data import
if nargin >0
    if isstruct(PATH_DISPLACEMENTS)
        param = PATH_DISPLACEMENTS;
        clear PATH_DISPLACEMENTS
    end
end

if ~exist('PATH_DISPLACEMENTS','var')
    [ffname,ffolder] = uigetfile('Choose the folder in which the slices are','*.mat*');
    PATH_DISPLACEMENTS = fullfile(ffolder, ffname);
    param.fullfilename_in = PATH_DISPLACEMENTS;
else
    [ffolder,ffname] = fileparts(PATH_DISPLACEMENTS);
end

%%
load(PATH_DISPLACEMENTS,'d'); % dispalcements structure e.g. from confocal_to_displacments.m
%%
figure;
plot3(d(1).r(:,1),d(1).r(:,2),d(1).r(:,3),'r.','DisplayName','reference');
hold on; plot3(d(2).r(:,1),d(2).r(:,2),d(2).r(:,3),'b.','DisplayName','deformed');
title('Data input RAW'); legend;
%%

% Convert everything to meters
for tp=1:2
    for dim = 1,3
        d(tp).r(:,dim) = d(tp).r(:,dim)/10^6;
        d(tp).dr(:,dim) = d(tp).dr(:,dim)/10^6;
    end
end


%% Convert to strains with calcF (local)
r_start = d(1).r;
r_start(:,3) = r_start(:,3)*0; % z=0 for reference state
r_end = d(end).r;
r_end(:,3) = d(end).dr(:,3); % relative to first tp

if param.do_debug
    figure;
    plot(r_start(:,1),r_start(:,3),'r.','DisplayName','reference');
    hold on; plot(r_end(:,1),r_end(:,3),'b.','DisplayName','deformed');
    title('Data input'); legend;
end

max_nr_pts = length(d(1).r(:,1))/200; % how many grid pointslength     (d(1).r(:,1))/200
num_neighbours = 10; % how many neighbours to consider for each grid point  %%40

[X_grid,Z_grid,dx] = create_grid(d,max_nr_pts);
%%
 res = calcF_for_strains(r_start(:,[1,3]),r_end(:,[1,3]),[X_grid(:),Z_grid(:)],num_neighbours,param);
 n_dim = 2;
% if false % 3d
% res = calcF_for_strains(r_start,r_end,[X_grid(:),Z_grid(:),Z_grid(:)*0],num_neighbours,param);
% n_dim = 3;
% else % 2d
%     res = calcF_for_strains(r_start(:,1:2),r_end(:,1:2),[X_grid(:),Z_grid(:)],num_neighbours,param);
%     n_dim = 2;
% end


%% Visualize and clean up results

% show displacements
figure('Name', 'Displacement');
subplot(2,1,1);
quiver(r_start(:,1),r_start(:,3),...
    -r_start(:,1)+r_end(:,1),-r_start(:,3)+r_end(:,3),0);
title('xz dispacements');
axis image

% subplot(2,1,2);
% quiver3(r_start(:,1),r_start(:,2),r_start(:,3),...
%     r_end(:,1)-r_start(:,1),r_end(:,2)-r_start(:,2),r_end(:,3)-r_start(:,3), 0);
% title('xyz displacements');


% calculated translation
figure('Name', 'Translation');
for dim =1:n_dim
subplot(2,2,dim);
imagesc(reshape(res.x0(:,dim),size(X_grid)))
end
subplot(2,2,4);
quiver(X_grid(:),Z_grid(:),...
    res.x0(:,1),res.x0(:,2),0);
%caxis([quantile(res.x0,0.05), quantile(res.x0,0.99)]);
title('Translation');


% calculated strains
figure('Name', 'Strains');
subplot(2,2,1)
imagesc(reshape(res.epsilon_xx,size(X_grid)))
%caxis([quantile(res.epsilon_xx,0.05), quantile(res.epsilon_xx,0.99)]);
subtitle('\epsilon_{xx}');

subplot(2,2,2)
imagesc(reshape(res.epsilon_yy,size(X_grid)))
%caxis([quantile(res.epsilon_yy,0.05), quantile(res.epsilon_yy,0.99)]);
subtitle('\epsilon_{zz}');

subplot(2,2,3)
imagesc(reshape(res.epsilon_xy,size(X_grid)))
%caxis([quantile(res.epsilon_xy,0.05), quantile(res.epsilon_xy,0.99)]);
subtitle('\epsilon_{xz}');

% subplot(2,2,4)
% imagesc(reshape(-res.epsilon_xx-res.epsilon_zz,size(X_grid)))
% %caxis([quantile(res.epsilon_xy,0.05), quantile(res.epsilon_xy,0.99)]);
% subtitle('estimated \epsilon_{zz}');

end



%% Sub-Functions
function res = calcF_for_strains(X,x,X_grid,n,param)
% Code to take two sets of particle positions, with an index that links the
% first set to the second, and calculate the local deformation gradient,
% the local principle stretches, and I1 (assuming plane stress)

% see also https://en.wikipedia.org/wiki/Finite_strain_theory


% X is a three column matrix with the X,Y,Z coordinates of the
% pre-deformation data set
% x is a three column matrix with the x,y,z coordinates of the
% post-deformation data set
% X_grid is the two column matrix with the interpolation points from the
% reference frame
% n is the number of nearest neighbours that you want to use to calculate
% the strain

n_dim = size(X,2);

epsilon_xx = zeros(length(X_grid),1);
epsilon_zz  = epsilon_xx;
epsilon_xz  = epsilon_xx;

if param.do_waitbar
wb = waitbar(0,'calcF @ displacements to strains');
end

for i=1:length(X_grid)
    
    inds_n = knnsearch(X,X_grid(i,:),'K',n);
    
        dX=X(inds_n,:)-repmat(X_grid(i,:),n,1); % The matrix of displacements from the gridpoint
    dx=x(inds_n,:)-repmat(X_grid(i,:),n,1);
    
    % for debugging
    if false
        figure('Position',[200,0,900,1200]);
        subplot(2,1,1)
        plot(X_grid(:,1),X_grid(:,2),'black.');
        hold on
        plot(X_grid(i,1),X_grid(i,2),'ro');
        plot(X(:,1),X(:,2),'.','Color',[0.5,0.5,0.5]);
        plot(X(inds_n,1),X(inds_n,2),'bo');
        plot(x(inds_n,1),x(inds_n,2),'go');
        subtitle('Black grid total, red current grid point, grey all X, blue selected X, green deformed selected x');
        axis image
        
        subplot(2,1,2);
        plot(dX(:,1),dX(:,2),'b.'); hold on; plot(dx(:,1),dx(:,2),'g.');
        title('relative coordinates');
        pause
    end
    
    

    
    if true % linear fit
        D=[ones(n,1),dX]; %
    else % quadratic fit
        D = [ones(n,1),dX, dX.^2, dX(:,1).*dX(:,2), dX(:,1).*dX(:,3), dX(:,2).*dX(:,3)];
    end
    
    A=D\dx; % Matlab-magic fitting with backslash
    
    x0(i,1:n_dim)=A(1,:); % Translation terms
    
    F = A(2:n_dim+1,:); % "Deformation gradient"
    
    E = (F+ F')/2 - eye(n_dim); % "strain tensor"
    
    epsilon_xx(i) = E(1,1);
    epsilon_zz(i) = E(2,2);
    epsilon_xz(i) = E(1,2);
    
    
    
    if false   % old stuff, can use eigenvalues to determine principal stresses
        %gradu=[dUdX(i) dUdY(i) 0; dVdX(i) dVdY(i) 0; dUdZ(i) dVdZ(i) dWdZ(i)];
        %epsilon_dot_ij=[A(2:3,1:2)+A(2:3,1:2)']/2;
        %epsilon_dot_ij=(gradu+gradu')/2;
        %dissip(i)=trace(epsilon_dot_ij*epsilon_dot_ij);
        C=A(2:3,:)*[A(2:3,:)]'; % cauchy strain tensor
        [~,D]=eig(C);
        I1(i)=sum(diag(D));
        foo=sort(diag(D));
        l1_squared(i)=foo(2);
        l2_squared(i)=foo(1);
    end
    
    if param.do_waitbar
    waitbar(i/length(X_grid),wb);
    end
end

if param.do_waitbar; close(wb); end

% note down results
res.x0=x0;
res.epsilon_xx=epsilon_xx;
res.epsilon_yy=epsilon_zz;
res.epsilon_xy=epsilon_xz;


end


