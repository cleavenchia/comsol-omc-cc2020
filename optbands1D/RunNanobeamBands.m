% TFunction to compute mechanical bandstructure of a nanobeam unit cell.
% Modified from previous version (???) for compatibility with COMSOL 5.x.
%
% Input arguments: P
% P: data structure consisting of following parameters
%	Emod: Young's modulus; P.nu: Poisson's ratio; P.rho: density;
%   nbands: no. of bands to solve for; 
%   kpts: no. of k-points to iterate over (excluding gamma point);
%   freq: frequency at which to start looking for bands;
%   maxdof = max no. of DoFs in mesh;
%   eveny = 1 to solve for modes that are even in y;
%   saveplots = 1 to save displacement and strain profiles at G/X points
%   and other parameters for drawUnitCell_....m
%
% Output: ds 
% ds: data structure containing following variables
%   P: input parameters, with length of beam and rotated elasticity matrix
%   freqs: eigenfrequencies of nanobeam; 
%   F: (kpts+1) x nbands array of eigenfrequencies
%   kx: x-components of wavevectors
%   kx_norm: normalized x-components of wavevectors
%   femG, femX: Gamma- and X-point data structures containing 
%       equ: equation model with material data (rho, D, E, nu); 
%       bnds: boundary conditions (bcs), indices of boundaries
%             where periodic, symmetric, and anti-symmetric conditions are
%             applied (pbc_inds, sym_inds, asym_inds)
%       xmesh: extended mesh info
%       sol: eigenvalues (lambda, 1 x nbands array) and eigenfreqs 
%            (freq = -lambda/(2*pi*i), 1 x nbands array)
%
% Cleaven Chia, 09/29/16


function ds = RunNanobeamBands(P,datLoc)

% import COMSOL class
import com.comsol.model.*
import com.comsol.model.util.*

ModelUtil.showProgress(true);
ModelUtil.clear();
clear model

% create COMSOL model named 'model' from which COMSOL methods can be called, 
% e.g. model.save
model = ModelUtil.create('model');

% utilFilesPath = 'G:\My Drive\OMC\COMSOL\FEMscripts20181224';
% addpath(utilFilesPath)

% constants
c = 299792458; % m/s
hbar = 1.05457148e-34; % J*s


% extract parameters from P
a = P.a;
wid = P.w;
thi = P.th;

if strcmp(P.xsect,'rect')
    thi = P.th/2;
%     evenz = P.mbevenz;
end

% if using triangular cross section, recalculate height of beam
if strcmp(P.xsect,'tri')
    thi = wid/(2*tan(P.theta*pi/180));
    P.mbevenz = 0;
end

nperiod = P.nperiod;
holeatedge = P.holeatedge; % 1/0 if unit cell terminates in middle of hole/dielectric
P.nholes = nperiod + holeatedge;


nbands = P.nbands;
kpts = P.kpts;
freq = P.obfreq;
eveny = P.obeveny;
evenz = P.obevenz;

max_dof = P.max_dof;


% prefixes for filenames
if eveny == 1
    txt_ysym = 'eveny';
    txt_ysol = 'even y';
elseif eveny == -1
    txt_ysym = 'oddy';
    txt_ysol = 'odd y';
else
    txt_ysym = 'noysym';
    txt_ysol = 'no y sym';
end

if evenz == 1
    txt_zsym = 'evenz';
    txt_zsol = 'even z';
elseif evenz == -1
    txt_zsym = 'oddz';
    txt_zsol = 'odd z';
else
    txt_zsym = 'nozsym';
    txt_zsol = 'no z sym';
end

% create base folder name
fBase = ['a',num2str(P.a*1e9,'%.0f'),'nm_',...
    'w',num2str(P.w*1e9,'%.0f'),'nm_', ...
    'hx',num2str(P.hx*1e9,'%.0f'),'nm_', ...
    'hy',num2str(P.hy*1e9,'%.0f'),'nm_',...
    'rxt',num2str(P.rxtal),'o'];
if strcmp(P.xsect,'tri')
    fBase = [num2str(P.theta,'%.0f'),'o_',fBase];
elseif strcmp(P.xsect,'rect')
    fBase = ['th',num2str(P.th*1e9,'%.0f'),'nm_',fBase];
end
if isfield(P,'prefname')
    fBase = [P.prefname,'_',fBase];
end
if isfield(P,'filRad') && P.filRad > 0
    fBase = [fBase,'_Rfil_',num2str(P.filRad*1e9,'%.1f'),'nm'];
end
% if ~isfield(P,'fileBase')
%     P = CreateFileBase(P);
%     disp(P.fileBase)
% %     ds.P = P;
% end
P.fileBase = fBase;

if ~exist([datLoc,fBase],'dir') && P.saveplots
    mkdir([datLoc,fBase])
end

geomname = 'ucell';

%% Define parameters for sweep over wavevectors
% parameter node
model.param.set('kx', '0');

% define k-points
k_liststr = ['0'];
for ki=0:kpts
    ds.kx(ki+1) = 0 + (pi/P.a)*ki/kpts;
    if ki > 0
        k_liststr = [k_liststr,', ',num2str(ds.kx(ki+1))];
    end
    k_paramstr{ki+1} = ['"k", "',num2str(ds.kx(ki+1)),'"'];
end

%% Set up geometry for unit cell
if isfield(P,'celltype') && strcmp(P.celltype,'blockTet')
    [model,P] = DrawBlockTet(model,P);
else
    [model,P] = DrawUnitCell(model,P);
end

if P.plotgeom
    figure;
    mphgeom(model,'ucell','facealpha',0.5)
    pathFig = [datLoc,fBase,'\',fBase,'_geom'];
    saveas(gcf,[pathFig,'.fig']);
    saveas(gcf,[pathFig,'.png']);
end
% beam = model.geom(geomname);    %handle for geometry node
% len = P.beamLen;
%display('Geometry done');

%% Define material and properties
P = LoadMaterialParams(P);
nbeam = P.nbeam;

matTags = mphmodel(model.material);

% create material nodes
if ~isfield(matTags,P.beamMat)
    bMat = model.material.create(P.beamMat);
else
    bMat = model.material(P.beamMat);
end
bMat.label(P.beamMat);
bMat_def = bMat.propertyGroup('def');

% optical properties - conductivity, rel permittivity, refractive index
% first/second element of cell array refers to value for air/beam (e.g. diamond)
% create air material node, if not already created
if ~isfield(matTags,'air')
    air = model.material.create('air');
else
    air = model.material('air');
end
air.label('Air');
air_def = air.propertyGroup('def');

obfem.sigma = {0,'1e-12[S/m]'};  % conductivity
obfem.epsilonr = {1,nbeam^2};    % relative permittivity
obfem.n = {1,nbeam};             % refractive index

% define optical properties of air and beam materials
air_ref = air.propertyGroup.create('air_ref', 'Refractive index');
air_def.set('electricconductivity', obfem.sigma{1});
air_def.set('relpermittivity', obfem.epsilonr{1});
air_def.set('relpermeability', 1);
air_ref.set('n', obfem.n{1});

bMat_ref = bMat.propertyGroup.create('bMat_ref', 'Refractive index');
bMat_def.set('electricconductivity', obfem.sigma{2});
bMat_def.set('relpermittivity', obfem.epsilonr{2});
bMat_def.set('relpermeability', 1);
bMat_ref.set('n', obfem.n{2});

% apply material to each domain
obfem.dia_domind = P.domSel.ucell;
bMat.selection.geom(geomname, 3);    %to select domain
bMat.selection.set(obfem.dia_domind);

obfem.air_domind = P.domSel.cyl;
air.selection.geom(geomname, 3);    %to select domain
air.selection.set(obfem.air_domind);

display(['Beam material: ',P.beamMat,' added']);

%% Set up physics (RF EMW freq domain) and define boundary conditions
emw = model.physics.create('emw', 'ElectromagneticWaves', geomname);
emw.selection.set([obfem.dia_domind, obfem.air_domind]);

% boundary conditions: default = PEC for boundaries adjacent to single domain
% - not applicable for boundaries adjacent to two domains (i.e. between nanobeam and air cylinder)
% (this is the continuity condition in COMSOL 3.5)
clear bnds

% periodic BC - set for faces in yz-plane at x = +/- a/2
perBCs = emw.create('perBCs', 'PeriodicCondition', 2);
perBCs.label('Periodic BC');
perBCs.set('PeriodicType', 'Floquet');
bnds.pbc_inds = [P.bndSel.Xsym,P.bndSel.Xend];
perBCs.selection.set(bnds.pbc_inds);
perBC_dest = perBCs.create('perBC_dest', 'DestinationDomains', 2);
perBC_dest.selection.set(P.bndSel.Xend);    %set face at x=a/2 as destination
perBCs.set('kFloquet', {'kx'; '0'; '0'});        %initialize Floquet vector

% Perfect magnetic conductor (PMC) - set for even modes
PMCbnd = emw.create('PMCbnd', 'PerfectMagneticConductor', 2);
PMCbnd.label('Perfect Magnetic Conductor');
bnds.pmc_inds = [];
if eveny == 1
    %set BC for faces in xz-plane containing point (0,0,0)
    bnds.pmc_inds = [bnds.pmc_inds,P.bndSel.Ysym];
end
if evenz == 1 && strcmp(P.xsect,'rect')
    %set BC for faces in xy-plane containing point (0,0,0)
    % for rectangular cross-section only
    bnds.pmc_inds = [bnds.pmc_inds,P.bndSel.Zsym];
end
if ~isempty(bnds.pmc_inds)
    PMCbnd.selection.set(bnds.pmc_inds);
else
    PMCbnd.active(false);
end


% Scattering boundary condition (SBC) - apply to ends of beam and curved bnd
% of air cylinder
scatbnd = emw.create('scatbnd', 'Scattering', 2);
scatbnd.label('Scattering Boundary Condition');
bnds.scat_inds = P.bndSel.cylCurv;
if ~isempty(bnds.scat_inds)
    scatbnd.selection.set(bnds.scat_inds);
else
    scatbnd.active(false);
end

% Perfect electric conductor (PEC) - set for odd modes
% compute boundary indices to check if these are the same as the 
% remaining PEC boundaries set by default
emw.feature('pec1').tag('PECbnd');
PECbnd = emw.feature('PECbnd');
PECbnd.label('Perfect Electric Conductor');
bnds.pec_inds = [];
if eveny == -1
    %set BC for faces in xz-plane containing point (0,0,0)
    bnds.pec_inds = [bnds.pec_inds,P.bndSel.Ysym];
end
if evenz == -1 && strcmp(P.xsect,'rect')
    %set BC for faces in xy-plane containing point (0,0,0)
    % for rectangular cross-section only
    bnds.pec_inds = [bnds.pec_inds,P.bndSel.Zsym];
end
if ~isempty(bnds.pec_inds)
    pec_inds_default = transpose(PECbnd.selection.entities(2));
    if ~isempty(setdiff(bnds.pec_inds, pec_inds_default))
        %display(['bnds from bndindex:' num2str(bnds.pec_inds)]);
        %display(['bnds from default:' num2str(pec_inds_default)]);
        error('perfect electric conductor - boundaries not set correctly');
%     else
%         display('boundaries set correctly');
%         display(['perfect electric conductor - bnds:' num2str(bnds.pec_inds)]);
    end
end

obfem.bnds = bnds;

display('EM Waves Frequency Domain added - boundary conditions done');

%% Add study and solver sequences
% add parametric and eigenfrequency study
study = model.study.create('study');
std_param = study.create('std_param', 'Parametric');
std_param.set('pname', 'kx');
std_param.set('plistarr', k_liststr);
std_param.set('punit', '');
std_eigv = study.create('std_eigv','Eigenfrequency');
std_eigv.set('neigsactive',true).set('neigs',nbands).set('eigunit', 'Hz');
std_eigv.set('shiftactive',true).set('shift',num2str(2*pi*freq));

solv = model.sol.create('solv');
solv.study('study');           % connect solver sequence to study node
solv.attach('study');         % comes from .m saved from GUI - needed?
solv_stdstep = solv.create('solv_stdstep', 'StudyStep'); % define study step, vars, solver node
solv_stdstep.set('study','study').set('studystep','std_eigv');
solv_vars = solv.create('solv_vars', 'Variables');
solv_vars.set('control','std_eigv');
solv_eigv = solv.create('solv_eigv', 'Eigenvalue');
solv_eigv.set('transform', 'eigenfrequency');
solv_eigv.set('control','std_eigv');
solv_eigv.set('eigref',num2str(2*pi*freq));
solv_eigv.feature('dDef').set('linsolver', 'spooles');
solv_eigv.feature('aDef').set('complexfun', 'off');

psolv = model.sol.create('psolv');
psolv.study('study');

% add batch job configuration for parameter sweep
pbatch = model.batch.create('pbatch', 'Parametric');
pbatch_solseq = pbatch.create('pbatch_solseq', 'Solutionseq');
pbatch.study('study');
pbatch.attach('study');
pbatch.set('pname', 'kx');
pbatch.set('plistarr', k_liststr);
pbatch.set('punit', '');
pbatch.set('err', true);
pbatch.set('control', 'std_param');
pbatch_solseq.set('psol', 'psolv');
pbatch_solseq.set('param', k_paramstr);
pbatch_solseq.set('seq', 'solv');

display('Study, solver, sweep and batch nodes added');

%% Add Mesh
fem = obfem;
fem.mesh_quality = 3;
mesh = model.mesh.create('mesh', 'ucell');
mesh.feature('size').set('hauto', fem.mesh_quality);
display(['Meshing with quality: ' num2str(fem.mesh_quality)]);
% mesh.autoMeshSize(fem.mesh_quality).run;

mesh.create('ftri2', 'FreeTri');
mesh.feature('ftri2').selection.set([P.bndSel.Xsym]);
mesh.run;

mesh.create('cpf1', 'CopyFace');
mesh.feature('cpf1').selection('source').set(P.bndSel.Xsym);
mesh.feature('cpf1').selection('destination').set(P.bndSel.Xend);
mesh.run;

mesh.create('ftet1', 'FreeTet');
mesh.feature('ftet1').selection.geom('ucell', 3);
mesh.feature('ftet1').selection.set([1 2]);
mesh.feature('ftet1').create('size1', 'Size');
mesh.feature('ftet1').feature('size1').set('hauto', fem.mesh_quality);
mesh.run;
%% Adjust mesh if max DOFs exceeded
mesh_ok = 0;
% Xmesh info - get degrees of freedom
fem.xmesh = mphxmeshinfo(model, 'soltag', 'solv', ...
                                   'studysteptag', 'solv_stdstep');
dofs = fem.xmesh.ndofs;
display(['Estimated no. of DoFs: ' num2str(dofs)]);

while (~mesh_ok) && (fem.mesh_quality < 10)
    while (dofs >= max_dof) && (fem.mesh_quality < 10)
        fem.mesh_quality = fem.mesh_quality + 1;
        display(['Meshing with quality: ' num2str(fem.mesh_quality)]);
        mesh.autoMeshSize(fem.mesh_quality).run;
        fem.xmesh = mphxmeshinfo(model, 'soltag', 'solv', ...
                                           'studysteptag', 'solv_stdstep');
        dofs = fem.xmesh.ndofs;
        display(['Estimated no. of DoFs: ' num2str(dofs)]);
    end
    mesh_ok = 1;
end

%% Solve for bands
solv.runAll;
pbatch.run;

%% Set up results node
% change name of default dataset
model.result.dataset('dset1').tag('dset');
dset = model.result.dataset('dset');
dset.set('solution', 'solv');
model.result.dataset('dset2').tag('pdset');
pdset = model.result.dataset('pdset');
pdset.set('solution', 'psolv');

if P.saveplots
    % create sector dataset
    xySymFac = 2^abs(eveny);
    zSym = abs(evenz)*strcmp(P.xsect,'rect');
    zSymFac = 2^zSym;
    
    dsetTags = mphmodel(model.result.dataset);
    
    if ~isfield(dsetTags,'pdset_sec')
        pdset_sec = model.result.dataset.create('pdset_sec', 'Sector3D');
    else
        pdset_sec = model.result.dataset('pdset_sec');
    end
    pdset_sec.label('M Sol Full Beam XY');
    pdset_sec.set('data', 'pdset');
    pdset_sec.set('method', 'twopoint');
    pdset_sec.setIndex('genpoints', '0', 0, 0); % set axis data
    pdset_sec.setIndex('genpoints', '0', 0, 1);
    pdset_sec.setIndex('genpoints', '0', 0, 2);
    pdset_sec.setIndex('genpoints', '0', 1, 0);
    pdset_sec.setIndex('genpoints', '0', 1, 1);
    pdset_sec.setIndex('genpoints', '1', 1, 2);
    pdset_sec.set('sectors', xySymFac);
    pdset_sec.set('trans', 'rotrefl');          % transformation: rotate and reflect
    pdset_sec.set('reflaxis', {'1' '0' '0'});   % reflection axis
    if eveny==-1
        pdset_sec.set('rotinv', 'on');  % odd symmetry about x-plane
        pdset_sec.set('reflinv', 'on');
    end
    pdsetPlot = 'pdset_sec';
    
    if zSym
        if ~isfield(dsetTags,'pdset_secZ')
            pdset_sec = model.result.dataset.create('pdset_secZ', 'Sector3D');
        else
            pdset_sec = model.result.dataset('pdset_secZ');
        end
        pdset_sec.label('M Sol Full Beam XYZ');
        pdset_sec.set('data', 'pdset_sec');
        pdset_sec.set('method', 'twopoint');
        pdset_sec.setIndex('genpoints', '0', 0, 0); % set axis data
        pdset_sec.setIndex('genpoints', '0', 0, 1);
        pdset_sec.setIndex('genpoints', '0', 0, 2);
        pdset_sec.setIndex('genpoints', '1', 1, 0);
        pdset_sec.setIndex('genpoints', '0', 1, 1);
        pdset_sec.setIndex('genpoints', '0', 1, 2);
        pdset_sec.set('sectors', zSymFac);
        pdset_sec.set('trans', 'rotrefl');          % transformation: rotate and reflect
        pdset_sec.set('reflaxis', {'0' '1' '0'});   % reflection axis
        if evenz==-1
            pdset_sec.set('rotinv', 'on');  % odd symmetry about z-plane
            pdset_sec.set('reflinv', 'on');
        end
        pdsetPlot = 'pdset_secZ';
        
    end
    
%     model.result.dataset.create('sec1', 'Sector3D');
%     model.result.dataset('sec1').set('trans', 'rotrefl');
%     model.result.dataset('sec1').set('reflaxis', {'1' '0' '0'});
%     model.result.dataset('sec1').set('data', 'pdset');
%     if ~eveny
%         model.result.dataset('sec1').set('reflinv', 'on');
%     end
    
    
    % create 3D plot group for displacement field
    dispplot = model.result.create('dispplot', 'PlotGroup3D');
    dispplot.set('data',pdsetPlot);
    dispplot.set('solrepresentation', 'solutioninfo');
    dispplot.set('titletype', 'none');
    dispplot_vol = dispplot.create('dispplot_vol', 'Volume');
    dispplot_vol.set('rangedataactive','on').set('rangecoloractive','on');
    dispplot_def = dispplot_vol.create('dispplot_def', 'Deform');
    dispplot_vol.set('data', 'parent');
    dispplot.run;

    % create 3D plot group for strain profile
    strplot = model.result.create('strplot', 'PlotGroup3D');
    strplot.set('data',pdsetPlot);
    strplot.set('solrepresentation', 'solutioninfo');
    strplot.set('titletype', 'none');
    strplot_slc = strplot.create('strplot_slc', 'Slice');
    strplot_slc.set('planetype', 'quick');
    strplot_slc.set('quickxmethod', 'coord').set('quickx', (1-holeatedge/2)*a);
    strplot_slc.set('rangedataactive','on').set('rangecoloractive','on');
    strplot_slc.set('data', 'parent');
    strplot.run;
    
    if isfield(P,'celltype') && strcmp(P.celltype,'blockTet')
        strplot2 = model.result.create('strplot2', 'PlotGroup3D');
        strplot2.set('data',pdsetPlot);
        strplot2.set('solrepresentation', 'solutioninfo');
        strplot2.set('titletype', 'none');
        strplot2_slc = strplot2.create('strplot2_slc', 'Slice');
        strplot2_slc.set('planetype', 'quick');
        strplot2_slc.set('quickxmethod', 'coord').set('quickx', (1-(1-holeatedge)/2)*a);
        strplot2_slc.set('rangedataactive','on').set('rangecoloractive','on');
        strplot2_slc.set('data', 'parent');
        strplot2.run;
    end
    
end

%% Save data and plots

% extract solution info from parameter sweep
sols = mphsolutioninfo(model);
lambda_inds = find(strcmp(sols.psolv.mapheaders,'lambda'));
kx_inds = find(strcmp(sols.psolv.mapheaders,'kx'));
inner_inds = find(strcmp(sols.psolv.mapheaders,'Inner'));
outer_inds = find(strcmp(sols.psolv.mapheaders,'Outer'));

% assemble solutions
for ki = 0:kpts
    % assemble eigenvalues and eigenfrequencies
    lambda_ki = find(sols.psolv.map(:,outer_inds)==ki+1);
    fem.sol.lambda = sols.psolv.map(lambda_ki,lambda_inds);
    fem.sol.freqs = abs(fem.sol.lambda)/(2*pi);
    for nb = 1:nbands
        ds.F(ki+1,nb) = fem.sol.freqs(nb);
    end
    ds.kx_norm = transpose(ds.kx/(pi/P.a));
    
    % assenmble eigenvector array - needed? kiv
    
    % save displacement and strain profile for all bands at gamma or X points
    if P.saveplots && (ki==0 || ki==kpts)   %in: for ki = 0:kpts
        for nb = 1:nbands %in: if P.saveplots && (ki==0 || ki==kpts)
            
            % strings for k-points
            if ki == 0  %in: for nb = 1:nbands
                kpt_txt = 'G';
            else
                kpt_txt = 'X';
            end
            
            dispExpr = 'abs(solid.disp)';
            dispMax = mphmax(model,dispExpr,'volume','Dataset','pdset',...
                             'solnum',nb,'outersolnum',ki+1);
            ds.dispMax(ki+1,nb) = dispMax;
                         
            % save strains for gamma-point, symmetric array
%             if ki == 0 && eveny == 1 && evenz == 1
%                 delta = 10e-9;
%                 xSiV = linspace(0,P.a,ceil(P.a/delta));
%                 ySiV = linspace(0,P.w/2,ceil(P.w/delta));
%                 zSiV = linspace(0,P.th/2,ceil(P.th/delta));
%                 
%                 [xm,ym,zm] = meshgrid(xSiV,ySiV,zSiV); % array of size length(yCoords) x length(xCoords(xi)) x length(zCoords)
%                 coord = transpose([xm(:),ym(:),zm(:)]);   % array of size 3x(length(xCoords(xi))*length(yCoords)*length(zCoords))
%                 
%                 [eXX,eYY,eZZ,eXY,eYZ,eXZ] = mphinterp(model,...
%                 {'solid.eXX','solid.eYY','solid.eZZ', ...
%                     'solid.eXY','solid.eYZ','solid.eXZ'},'coord',coord,...
%                     'dataset','pdset','edim',3,'selection','all','solnum',nb,'outersolnum',ki+1);
%                 for ci = 1:size(coord,2)
%                     eTens = [eXX(ci), eXY(ci), eXZ(ci);
%                             eXY(ci), eYY(ci), eYZ(ci);
%                             eXZ(ci), eYZ(ci), eZZ(ci)];
% 
%                     % then rotate into [111] and [-111] bases
%                     [e111, em111] = rotateStrainSiV(eTens,P.rxtal);
% 
%                     % extract relevant strain components from strain tensors in [111] and [-111] bases
%                     e111YY = e111(2,2); 
%                     e111ZZ = e111(3,3);
%                     e111XY = e111(1,2); 
%                     e111XZ = e111(1,3);
%                     e111YZ = e111(2,3);
% 
%                     em111YY = em111(2,2);
%                     em111ZZ = em111(3,3);
%                     em111XY = em111(1,2);
%                     em111XZ = em111(1,3);
%                     em111YZ = em111(2,3);
% 
%                     % calc transverse strain coupling (not normalized)
%                     betaG = P.dg*(e111YY-e111ZZ) + P.fg*e111XY;
%                     gammaG = -2*P.dg*e111YZ + P.fg*e111XZ;
%                     lambdaG_111(nb,ci) = sqrt(real(betaG)^2+real(gammaG)^2);
% 
%                     betaGm = P.dg*(em111YY-em111ZZ) + P.fg*em111XY;
%                     gammaGm = -2*P.dg*em111YZ + P.fg*em111XZ;
%                     lambdaG_m111(nb,ci) = sqrt(real(betaGm)^2+real(gammaGm)^2);
%                 end
%                 
%                 % find max for each mode
%                 [lambdaG_111Max, lambdaG_111MaxIdx] = max(lambdaG_111,[],2);
%                 [lambdaG_m111Max, lambdaG_m111MaxIdx] = max(lambdaG_m111,[],2);
%                 
%                 lambdaG_111MaxCoord = coord(:,lambdaG_111MaxIdx);
%                 lambdaG_m111MaxCoord = coord(:,lambdaG_m111MaxIdx);
%                 
%                 % save to data struct
%                 ds.lambdaG_111Max = lambdaG_111Max;
%                 ds.lambdaG_111MaxIdx = lambdaG_111MaxIdx;
%                 ds.lambdaG_111MaxCoord = lambdaG_111MaxCoord;
%                 
%                 ds.lambdaG_m111Max = lambdaG_m111Max;
%                 ds.lambdaG_m111MaxIdx = lambdaG_m111MaxIdx;
%                 ds.lambdaG_m111MaxCoord = lambdaG_m111MaxCoord;
%                 
%                 % plot
% %                 figure; mphgeom(model,'ucell','facealpha',0); box on
%                 
%             end
            
            % plot 3D displacement profile
            
            dispplot.set('looplevel',{num2str(nb) num2str(ki+1)});
            dispplot_vol.set('expr',dispExpr);
            dispplot_vol.set('rangedatamin','0').set('rangedatamax',dispMax);
            dispplot_vol.set('rangecolormin','0').set('rangecolormax',dispMax);
            dispplot.run;
            
            figure;
            try %in: for nb = 1:nbands
                mphplot(model,'dispplot');
            catch err
            end
            title(['Displacement, ',txt_ysol,', ',txt_zsol,', ',kpt_txt,'-point, ',...
                   'band no. ',num2str(nb),', ',...
                   '\omega_m = ' num2str(ds.F(ki+1,nb)/1e9) ' GHz']);
            %title(['Displacement at ' kpt_txt '-point, band no. ' num2str(nb) ', eigenfreq = ' num2str(ds.F(ki+1,nb)/1e9) ' GHz']);
            colorbar('eastoutside');
            caxis([0 dispMax]);
            colormap(colortable('Rainbow'));
            daspect([1 1 1]);
            view(3)
            %axis tight
            axis off
            
            % filenames of displacement plots
            fname_fig = [txt_ysym,'_',txt_zsym,'_disp_',kpt_txt,'_band_',num2str(nb),'.png'];
            pathFig = [datLoc,fBase,'\',fname_fig];
            saveas(gcf,pathFig);
                        
            % plot cross-sectional strain profile
            strExpr = 'ucell.solid.eXX+ucell.solid.eYY+ucell.solid.eZZ';
            absStrExpr = ['abs(' strExpr ')'];
            strMax = mphmax(model,absStrExpr,'volume','Dataset','pdset',...
                             'solnum',nb,'outersolnum',ki+1);
            ds.strMax(ki+1,nb) = strMax;
            %strplot.set('solnum', nb);
            strplot.set('looplevel',{num2str(nb) num2str(ki+1)});
            strplot_slc.set('expr', strExpr);
            strplot_slc.set('rangedatamin', -strMax).set('rangedatamax', strMax);
            strplot_slc.set('rangecolormin', -strMax).set('rangecolormax', strMax);
            strplot_slc.set('colortable', 'WaveLight');
            strplot.run;
            
            figure;
            try
                mphplot(model,'strplot');
            catch err
            end
            title(['Strain, ',txt_ysol,', ',txt_zsol,', ',kpt_txt,'-point, ',...
                   'band no. ',num2str(nb),', ',...
                   '\omega_m = ' num2str(ds.F(ki+1,nb)/1e9) ' GHz']);
            %title(['Strain at ' kpt_txt '-point, band no. ' num2str(nb) ', eigenfreq = ' num2str(ds.F(ki+1,nb)/1e9) ' GHz']);
            colorbar('eastoutside');
            caxis([-strMax strMax]);
            colormap(colortable('WaveLight'));
            daspect([1 1 1]);
            view(90,0)
            %axis tight
            axis off
            
            % filenames of strain plots
            fname_fig = [txt_ysym,'_',txt_zsym,'_strain_',kpt_txt,'_band_',num2str(nb),'.png'];
            pathFig = [datLoc,fBase,'\',fname_fig];
            saveas(gcf,pathFig);
            
            if isfield(P,'celltype') && strcmp(P.celltype,'blockTet')
                strplot2.set('looplevel',{num2str(nb) num2str(ki+1)});
                strplot2_slc.set('expr', strExpr);
                strplot2_slc.set('rangedatamin', -strMax).set('rangedatamax', strMax);
                strplot2_slc.set('rangecolormin', -strMax).set('rangecolormax', strMax);
                strplot2_slc.set('colortable', 'WaveLight');
                strplot.run;

                figure;
                try
                    mphplot(model,'strplot2');
                catch err
                end
                title(['Strain, ',txt_ysol,', ',txt_zsol,', ',kpt_txt,'-point, ',...
                       'band no. ',num2str(nb),', ',...
                       '\omega_m = ' num2str(ds.F(ki+1,nb)/1e9) ' GHz']);
                %title(['Strain at ' kpt_txt '-point, band no. ' num2str(nb) ', eigenfreq = ' num2str(ds.F(ki+1,nb)/1e9) ' GHz']);
                colorbar('eastoutside');
                caxis([-strMax strMax]);
                colormap(colortable('WaveLight'));
                daspect([1 1 1]);
                view(90,0)
                %axis tight
                axis off

                % filenames of strain plots
                fname_fig = [txt_ysym,'_',txt_zsym,'_strain2_',kpt_txt,'_band_',num2str(nb),'.png'];
                pathFig = [datLoc,fBase,'\',fname_fig];
                saveas(gcf,pathFig);
            end
            
            close all;
        end %of: for nb = 1:nbands
        
        % save fem data struct
        if ki == 0 %in: for nb = 1:nbands
            ds.femG = fem;
        end
        
        if ki == kpts %in: for nb = 1:nbands
            ds.femX = fem;
        end


    end %of: if P.saveplots && (ki==0 || ki==kpts) 
    
    

end %of: for ki = 0:kpts
%display('Postprocessing done');

if P.savedat
    mphfname = ['Bands_',txt_ysym,'_',txt_zsym,'.mph'];
    path_mph = [datLoc,fBase,'\',mphfname];
    mphsave(model, path_mph);
end
ModelUtil.clear();
%display('Model and data saved. Run complete');
% rmpath(utilFilesPath)
end
