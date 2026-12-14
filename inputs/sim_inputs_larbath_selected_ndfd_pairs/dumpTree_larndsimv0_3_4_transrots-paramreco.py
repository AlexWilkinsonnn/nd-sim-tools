"""
Converts ROOT file created by edep-sim and passed through translations and rotations
into HDF5 format. Optionally adds ND parameterised reco (this would be produced with the same genie
info processed through edep-sim with the ND geom rather than larbath)
Optionally (--electron_file) adds fd_deps_electron: the FD deposits of the lepton-swapped LAr-bath
edep-sim run, for every written event (same eventIDs as fd_deps): events with a muon as primary lepton
are mu -> e swapped, the others (NC, nue CC, ...) are the same generator event, unchanged.
electron_file is the untrimmed Edepsim_ana.py output of the swapped run made with
--fixed_throws_file <input_file>: each event has the same ND throw and FD vertex (same FD vertex
position and orientation) as its partner in input_file.
"""
from math import sqrt

import numpy as np
import h5py, fire

from ROOT import TFile

# Output array datatypes
segments_dtype = np.dtype([("eventID", "u4"), ("trackID", "u4"), ("uniqID", "u4"), ("pdgID", "i4"),
                           ("x_start", "f4"), ("x_end", "f4"), ("x", "f4"),
                           ("y_start", "f4"), ("y_end", "f4"), ("y", "f4"),
                           ("z_start", "f4"), ("z_end", "f4"), ("z", "f4"),
                           ("t_start", "f4"), ("t_end", "f4"), ("t", "f4"),
                           ("t0_start", "f4"), ("t0_end", "f4"), ("t0", "f4"),
                           ("n_electrons", "u4"), ("n_photons", "u4"),
                           ("tran_diff", "f4"), ("long_diff", "f4"),
                           ("dx", "f4"), ("dEdx", "f4"), ("dE", "f4"),
                           ("pixel_plane", "i4")])

vertices_dtype = np.dtype([("eventID","u4"),("x_vert","f4"),("y_vert","f4"),("z_vert","f4")])

nd_ehad_dtype = np.dtype([
    ("eventID", "u4"),
    ("nd_true_had_edep", "f4"), ("nd_true_had_out_edep", "f4"),
    ("nd_true_had_cont_edep", "f4"), ("nd_true_had_act_edep", "f4"),
    ("hadTrue", "f4")
])

fd_ehad_dtype = np.dtype([
    ("eventID", "u4"),
    ("fd_true_had_edep", "f4"), ("fd_true_had_out_edep", "f4"),
    ("fd_true_had_cont_edep", "f4"), ("fd_true_had_act_edep", "f4"),
    ("fd_true_had_edep_collar", "f4"), ("hadTrue", "f4")
])

depos_dtype = np.dtype([("eventID", "u4"), ("uniqID", "u4"),
                        ("x_start", "f4"), ("x_end", "f4"), ("x", "f4"),
                        ("y_start", "f4"), ("y_end", "f4"), ("y", "f4"),
                        ("z_start", "f4"), ("z_end", "f4"), ("z", "f4"),
                        ("t0_start", "f8"), ("t0_end", "f8"), ("t0", "f8"),
                        ("dx", "f4"), ("dEdx", "f4"), ("dE", "f4"),
                        ("outsideNDLAr", "i4")])

paramreco_dtype = np.dtype([("eventID", "u4"), ("cafTree_event", "u4"),
                            ("isFHC", "u4"), ("isCC", "u4"),
                            ("nuPDG", "i4"),
                            ("NuMomX", "f4"), ("NuMomY", "f4"), ("NuMomZ", "f4"),
                            ("Ev", "f4"),
                            ("mode", "i4"),
                            ("LepPDG", "i4"),
                            ("LepMomX", "f4"), ("LepMomY", "f4"), ("LepMomZ", "f4"),
                            ("LepE", "f4"), ("LepNuAngle", "f4"),
                            ("Q2", "f4"), ("W", "f4"), ("X", "f4"), ("Y", "f4"),
                            ("nFSP", "u4"),
                            ("nP", "u4"), ("nN", "u4"),
                            ("nipip", "u4"), ("nipim", "u4"), ("nipi0", "u4"),
                            ("nikp", "u4"), ("nikm", "u4"), ("nik0", "u4"),
                            ("niem", "u4"), ("niother", "u4"),
                            ("nNucleus", "u4"), ("nUNKNOWN", "u4"),
                            ("eP_ke", "f4"), ("eN_ke", "f4"),
                            ("ePip_ke", "f4"), ("ePim_ke", "f4"), ("ePi0_ke", "f4"), ("eOther_ke", "f4"),
                            ("ND_Ehad_reco", "f4"), ("ND_Ehad_reco_nopile", "f4"),
                            ("ND_eRecoP", "f4"), ("ND_eRecoN", "f4"),
                            ("ND_eRecoPip", "f4"), ("ND_eRecoPim", "f4"), ("ND_eRecoPi0", "f4"),
                            ("ND_eRecoOther", "f4"), ("pileup_energy", "f4"),
                            ("det_x", "i4"),
                            ("vtx_x", "f4"), ("vtx_y", "f4"), ("vtx_z", "f4"),
                            ("Ev_reco", "f4"), ("Elep_reco", "f4"),
                            ("theta_reco", "f4"),
                            ("reco_numu", "i4"), ("reco_nue", "i4"),
                            ("reco_nc", "i4"), ("reco_q", "i4"),
                            ("muon_contained", "u4"), ("muon_tracker", "u4"),
                            ("muon_ecal", "u4"), ("muon_exit", "u4"),
                            ("reco_lepton_pdg", "u4"),
                            ("muon_endpoint_x", "f4"), ("muon_endpoint_y", "f4"),
                            ("muon_endpoint_z", "f4"),
                            ("Ehad_veto", "f4")])

paramreco_part_dtype = np.dtype([("eventID", "u4"), ("partID", "u4"),
                                ("RecoPdg", "i4"),
                                ("RecoE", "f4"), ("RecoPx", "f4"), ("RecoPy", "f4"), ("RecoPz", "f4"),
                                ("RecoTrkLen", "f4"), ("RecoTrkFrontdEdX", "f4"), ("RecoTrkEnddEdX", "f4"),
                                ("RecoTrkEndpointBall", "f4"), ("RecoTrkCalo", "f4")])

primaries_dtype = np.dtype([("eventID", "u4"),
                            ("pdg", "u4"),
                            ("p0_MeV", "f4"), ("p1_MeV", "f4"), ("p2_MeV", "f4"), ("p3_MeV", "f4")])

lepton_dtype = np.dtype([("eventID", "u4"),
                         ("pdg", "u4"),
                         ("p0_MeV", "f4"), ("p1_MeV", "f4"), ("p2_MeV", "f4"), ("p3_MeV", "f4"),
                         ("nn_lep_contained_prob", "f4"), ("nn_lep_tracker_prob", "f4"),
                         ("lep_ke_outside_ndlar_MeV", "f4")])

def fd_deps_from_event(ev, i_event):
    """FD deposits of one Edepsim_ana.py myEvents entry, in depos_dtype: the same columns as the
    fd_deps loop in dump() (positions at the FD throw, uniqID = deposit index)."""
    n = int(ev.nEdeps)
    def br(name):
        return np.array([getattr(ev, name)[i] for i in range(n)], dtype=np.float64)
    dep = np.empty(n, dtype=depos_dtype)
    dep["eventID"] = i_event
    dep["uniqID"] = np.arange(n)
    for c in "xyz":
        dep[c + "_start"] = br("fd_deps_start_{}_cm_pair_nd_nonecc".format(c))
        dep[c + "_end"] = br("fd_deps_stop_{}_cm_pair_nd_nonecc".format(c))
        dep[c] = (dep[c + "_start"] + dep[c + "_end"]) / 2.
    dep["t0_start"] = br("deps_start_t_us")
    dep["t0_end"] = br("deps_stop_t_us")
    dep["t0"] = (dep["t0_start"] + dep["t0_end"]) / 2.
    # same precision as the fd_deps loop: differences and squares in float32, sqrt in float64
    dx = np.sqrt(((dep["x_end"] - dep["x_start"])**2 + (dep["y_end"] - dep["y_start"])**2
                  + (dep["z_end"] - dep["z_start"])**2).astype(np.float64))
    dep["dx"] = dx
    dep["dE"] = br("deps_E_MeV")
    dep["dEdx"] = np.divide(dep["dE"].astype(np.float64), dx, out=np.zeros(n), where=dx > 0)
    dep["outsideNDLAr"] = -1
    return dep

def primaries_from_event(ev, i_event):
    """GENIE primaries of one myEvents entry, in primaries_dtype (same columns as in dump())."""
    n = int(ev.Genie_nParts)
    prim = np.empty(n, dtype=primaries_dtype)
    prim["eventID"] = i_event
    prim["pdg"] = [ev.GenieParts_pdg[i] for i in range(n)]
    for k in range(4):
        prim["p{}_MeV".format(k)] = [getattr(ev, "GenieParts_p{}_MeV".format(k))[i] for i in range(n)]
    return prim

def lepton_fd_from_event(ev, i_event):
    """Final-state lepton of one myEvents entry, in lepton_dtype: GENIE pdg and 4-momentum only.
    The ND columns (NN probabilities, kinetic energy outside ND-LAr) are NaN: no ND counterpart."""
    lep = np.empty(1, dtype=lepton_dtype)
    lep["eventID"] = i_event
    lep["pdg"] = ev.Genie_final_lep_pdg
    for k in range(4):
        lep["p{}_MeV".format(k)] = getattr(ev, "Genie_final_lep_p{}_MeV".format(k))
    lep["nn_lep_contained_prob"] = np.nan
    lep["nn_lep_tracker_prob"] = np.nan
    lep["lep_ke_outside_ndlar_MeV"] = np.nan
    return lep

def fd_ehad_from_event(ev, i_event, had_true):
    """FD hadronic deposited energies [GeV] of one myEvents entry, in fd_ehad_dtype (as in dump())."""
    eh = np.empty(1, dtype=fd_ehad_dtype)
    eh["eventID"] = i_event
    eh["fd_true_had_edep"] = ev.FD_TrueHadEdep * 0.001
    eh["fd_true_had_out_edep"] = ev.FD_TrueHadOutEdep * 0.001
    eh["fd_true_had_cont_edep"] = ev.FD_TrueHadContEdep * 0.001
    eh["fd_true_had_act_edep"] = ev.FD_TrueHadActEdep * 0.001
    eh["fd_true_had_edep_collar"] = ev.FD_TrueHadEdepCollar * 0.001
    eh["hadTrue"] = had_true
    return eh

# Lepton-swapped (electron) datasets: name -> dtype. Same eventIDs as their muon counterparts.
ELECTRON_DATASETS = {"fd_deps_electron": depos_dtype, "primaries_electron": primaries_dtype,
                     "lepton_electron": lepton_dtype, "fd_ehad_electron": fd_ehad_dtype}

# Prep HDF5 file for writing
def initHDF5File(output_file, paramreco, lepton_swap=False):
    with h5py.File(output_file, 'w') as f:
        f.create_dataset('segments', (0,), dtype=segments_dtype, maxshape=(None,))
        f.create_dataset('vertices', (0,), dtype=vertices_dtype, maxshape=(None,))
        f.create_dataset('fd_ehad', (0,), dtype=fd_ehad_dtype, maxshape=(None,))
        f.create_dataset('fd_ehad_trim', (0,), dtype=fd_ehad_dtype, maxshape=(None,))
        f.create_dataset('fd_deps', (0,), dtype=depos_dtype, maxshape=(None,))
        f.create_dataset('fd_deps_trim', (0,), dtype=depos_dtype, maxshape=(None,))
        f.create_dataset('fd_vertices', (0,), dtype=vertices_dtype, maxshape=(None,))
        if lepton_swap:
            for name, dt in ELECTRON_DATASETS.items():
                f.create_dataset(name, (0,), dtype=dt, maxshape=(None,))
        if paramreco:
            f.create_dataset("nd_ehad", (0,), dtype=nd_ehad_dtype, maxshape=(None,))
            f.create_dataset('nd_paramreco', (0,), dtype=paramreco_dtype, maxshape=(None,))
            f.create_dataset('nd_paramreco_part', (0,), dtype=paramreco_part_dtype, maxshape=(None,))
        f.create_dataset('primaries', (0,), dtype=primaries_dtype, maxshape=(None,))
        f.create_dataset('lepton', (0,), dtype=lepton_dtype, maxshape=(None,))

# Resize HDF5 file and save output arrays
def updateHDF5File(
    output_file, segments, vertices, fd_deps, fd_deps_trim, fd_vertices, fd_ehad, fd_ehad_trim, nd_ehad, nd_paramreco, nd_paramreco_part, primaries, lepton,
    electron=None
):
    electron = electron or {}
    if any([
        len(segments), len(vertices), len(fd_deps), len(fd_deps_trim), len(fd_vertices),
        len(fd_ehad), len(fd_ehad_trim), len(nd_ehad), len(nd_paramreco), len(nd_paramreco_part), len(primaries), len(lepton),
        any(len(v) for v in electron.values())
    ]):
        with h5py.File(output_file, 'a') as f:
            for name, arr in electron.items():
                if len(arr):
                    n_e = len(f[name])
                    f[name].resize((n_e+len(arr),))
                    f[name][n_e:] = arr

            if len(segments):
                nseg = len(f['segments'])
                f['segments'].resize((nseg+len(segments),))
                f['segments'][nseg:] = segments

            if len(vertices):
                nvert = len(f['vertices'])
                f['vertices'].resize((nvert+len(vertices),))
                f['vertices'][nvert:] = vertices

            if len(fd_deps):
                ndeps = len(f['fd_deps'])
                f['fd_deps'].resize((ndeps+len(fd_deps),))
                f['fd_deps'][ndeps:] = fd_deps
                
            if len(fd_deps_trim):
                ndeps_trim = len(f['fd_deps_trim'])
                f['fd_deps_trim'].resize((ndeps_trim+len(fd_deps_trim),))
                f['fd_deps_trim'][ndeps_trim:] = fd_deps_trim

            if len(fd_vertices):
                nvert = len(f['fd_vertices'])
                f['fd_vertices'].resize((nvert+len(fd_vertices),))
                f['fd_vertices'][nvert:] = fd_vertices
    
            if len(fd_ehad):
                nfd_ehad = len(f['fd_ehad'])
                f['fd_ehad'].resize((nfd_ehad+len(fd_ehad),))
                f['fd_ehad'][nfd_ehad:] = fd_ehad

            if len(fd_ehad_trim):
                nfd_ehad_trim = len(f['fd_ehad_trim'])
                f['fd_ehad_trim'].resize((nfd_ehad_trim+len(fd_ehad_trim),))
                f['fd_ehad_trim'][nfd_ehad_trim:] = fd_ehad_trim

            if len(nd_ehad):
                nnd_ehad = len(f['nd_ehad'])
                f['nd_ehad'].resize((nnd_ehad+len(nd_ehad),))
                f['nd_ehad'][nnd_ehad:] = nd_ehad

            if len(nd_paramreco):
                nprec = len(f['nd_paramreco'])
                f['nd_paramreco'].resize((nvert+len(nd_paramreco),))
                f['nd_paramreco'][nprec:] = nd_paramreco
                
            if len(nd_paramreco_part):
                nprec_part = len(f['nd_paramreco_part'])
                f['nd_paramreco_part'].resize((nvert+len(nd_paramreco_part),))
                f['nd_paramreco_part'][nprec_part:] = nd_paramreco_part

            if len(primaries):
                nprim = len(f['primaries'])
                f['primaries'].resize((nvert+len(primaries),))
                f['primaries'][nprim:] = primaries

            if len(lepton):
                nlep = len(f['lepton'])
                f['lepton'].resize((nvert+len(lepton),))
                f['lepton'][nlep:] = lepton

# Read a file and dump it.
def dump(input_file, input_file_trim, output_file, param_reco_file=None, min_nEdeps=20, electron_file=None):
    # The input file is generated in a previous test (100TestTree.sh).
    inputFile = TFile(input_file)
    inputFileTrim = TFile(input_file_trim)
    # Get the input tree out of the file.
    inputTree = inputFile.Get("myEvents")
    inputTreeTrim = inputFileTrim.Get("myEvents")
    has_trim_uniqID = bool(inputTreeTrim.GetBranch("deps_uniqID"))
    if not has_trim_uniqID:
        print("WARNING: trimmed input has no deps_uniqID branch; fd_deps_trim uniqID will be renumbered 0..n-1")

    # Get the caf tree for the param reco if it exists
    if param_reco_file is not None:
        paramrecoFile = TFile(param_reco_file)
        paramrecoTree = paramrecoFile.Get("caf")
        if paramrecoTree.GetEntries() != inputTree.GetEntries():
            raise ValueError(
                "param reco tree and edep-sim tree have different number of events: {} and {}".format(
                    paramrecoTree.GetEntries(), inputTree.GetEntries()
                )
            )
        paramrecoTree_itr = iter(paramrecoTree)

    # Lepton-swapped (mu -> e) events thrown like input_file (Edepsim_ana.py --fixed_throws_file), if given
    if electron_file is not None:
        electronFile = TFile(electron_file)
        electronTree = electronFile.Get("myEvents")
        if not electronTree:
            raise ValueError("no myEvents tree in {}".format(electron_file))
        if electronTree.GetEntries() != inputTree.GetEntries():
            raise ValueError("{} has {} entries, {} has {}: not the same events".format(
                electron_file, electronTree.GetEntries(), input_file, inputTree.GetEntries()))
        n_ele_written, n_ele_swapped, n_ele_pdg_mismatch = 0, 0, 0

    # Prep output file
    initHDF5File(output_file, param_reco_file is not None, electron_file is not None)

    segments_list = list()
    fd_depos_list = list()
    fd_depos_trim_list = list()
    vertices_list = list()
    fd_vertices_list = list()
    nd_ehad_list = list()
    fd_ehad_list = list()
    fd_ehad_list_trim = list()
    param_reco_list = list()
    param_reco_part_list = list()
    primaries_list = list()
    lepton_list = list()
    electron_lists = {name: list() for name in ELECTRON_DATASETS}

    for i_event, (event, event_trim) in enumerate(zip(inputTree, inputTreeTrim)):
        if ((i_event) % 50 == 0):
            print(i_event)

        if not event.nd_fd_throws_passed:
            print("Throws for event {} failed, skipping".format(i_event))
            if param_reco_file is not None:
                next(paramrecoTree_itr)
            continue

        # Events that result in generate no packets in larnd-sim stage cause problems so try to
        # minimise these. Shouldn't be selecting these events anyway
        if event.nEdeps < min_nEdeps:
            print(
                "Event has too few energy deposition {} < {}, skipping".format(
                    event.nEdeps, min_nEdeps
                )
            )
            if param_reco_file is not None:
                next(paramrecoTree_itr)
            continue

        # Get the ND vertex
        vertex = np.empty(1, dtype=vertices_dtype)
        vertex["eventID"] = i_event
        vertex["x_vert"] = event.nd_vtx_cm_nonecc[0]
        vertex["y_vert"] = event.nd_vtx_cm_nonecc[1]
        vertex["z_vert"] = event.nd_vtx_cm_nonecc[2]
        vertices_list.append(vertex)

        # Dump the ND segments that have gone through geoEff translations and rotations
        segment = np.empty(event.nEdeps, dtype=segments_dtype)
        for (
            i_seg, (
                dep_E, start_t, stop_t, start_x, stop_x, start_y, stop_y, start_z, stop_z, trackID
            )
        ) in enumerate(
            zip(
                event.deps_E_MeV,
                event.deps_start_t_us, event.deps_stop_t_us,
                event.nd_deps_start_x_cm_nonecc, event.nd_deps_stop_x_cm_nonecc,
                event.nd_deps_start_y_cm_nonecc, event.nd_deps_stop_y_cm_nonecc,
                event.nd_deps_start_z_cm_nonecc, event.nd_deps_stop_z_cm_nonecc,
                event.deps_trkID
            )
        ):
            segment[i_seg]["eventID"] = i_event
            segment[i_seg]["x_start"] = start_x
            segment[i_seg]["y_start"] = start_y
            segment[i_seg]["z_start"] = start_z
            segment[i_seg]["t0_start"] = start_t
            segment[i_seg]["t_start"] = 0
            segment[i_seg]["x_end"] = stop_x
            segment[i_seg]["y_end"] = stop_y
            segment[i_seg]["z_end"] = stop_z
            segment[i_seg]["t0_end"] = stop_t
            segment[i_seg]["t_end"] = 0
            segment[i_seg]["dE"] = dep_E
            xd = segment[i_seg]["x_end"] - segment[i_seg]["x_start"]
            yd = segment[i_seg]["y_end"] - segment[i_seg]["y_start"]
            zd = segment[i_seg]["z_end"] - segment[i_seg]["z_start"]
            dx = sqrt(xd**2 + yd**2 + zd**2)
            segment[i_seg]["dx"] = dx
            segment[i_seg]["x"] = (
                (segment[i_seg]["x_start"] + segment[i_seg]["x_end"]) / 2.
            )
            segment[i_seg]["y"] = (
                (segment[i_seg]["y_start"] + segment[i_seg]["y_end"]) / 2.
            )
            segment[i_seg]["z"] = (
                (segment[i_seg]["z_start"] + segment[i_seg]["z_end"]) / 2.
            )
            segment[i_seg]["t0"] = (
                (segment[i_seg]["t0_start"] + segment[i_seg]["t0_end"]) / 2.
            )
            segment[i_seg]["t"] = 0
            segment[i_seg]["dEdx"] = segment[i_seg]["dE"] / dx if dx > 0 else 0
            segment[i_seg]["n_electrons"] = 0
            segment[i_seg]["long_diff"] = 0
            segment[i_seg]["tran_diff"] = 0
            segment[i_seg]["pixel_plane"] = 0
            segment[i_seg]["n_photons"] = 0
            segment[i_seg]["trackID"] = trackID
            segment[i_seg]["uniqID"] = i_seg
        segments_list.append(segment)

        # Dump the FD deps + vertex.
        # The deps do not need to be in the segment format required to larnd-sim
        vertex_fd = np.empty(1, dtype=vertices_dtype)
        vertex_fd["eventID"] = i_event
        vertex_fd["x_vert"] = event.fd_vtx_cm_pair_nd_nonecc[0]
        vertex_fd["y_vert"] = event.fd_vtx_cm_pair_nd_nonecc[1]
        vertex_fd["z_vert"] = event.fd_vtx_cm_pair_nd_nonecc[2]
        fd_vertices_list.append(vertex_fd)

        dep = np.empty(event.nEdeps, dtype=depos_dtype)
        for (
            i_dep, (dep_E, start_t, stop_t, start_x, stop_x, start_y, stop_y, start_z, stop_z)
        ) in enumerate(
            zip(
                event.deps_E_MeV,
                event.deps_start_t_us, event.deps_stop_t_us,
                event.fd_deps_start_x_cm_pair_nd_nonecc, event.fd_deps_stop_x_cm_pair_nd_nonecc,
                event.fd_deps_start_y_cm_pair_nd_nonecc, event.fd_deps_stop_y_cm_pair_nd_nonecc,
                event.fd_deps_start_z_cm_pair_nd_nonecc, event.fd_deps_stop_z_cm_pair_nd_nonecc,
            )
        ):
            dep[i_dep]["eventID"] = i_event
            dep[i_dep]["x_start"] = start_x
            dep[i_dep]["y_start"] = start_y
            dep[i_dep]["z_start"] = start_z
            dep[i_dep]["t0_start"] = start_t
            dep[i_dep]["x_end"] = stop_x
            dep[i_dep]["y_end"] = stop_y
            dep[i_dep]["z_end"] = stop_z
            dep[i_dep]["t0_end"] = stop_t
            dep[i_dep]["dE"] = dep_E
            xd = dep[i_dep]["x_end"] - dep[i_dep]["x_start"]
            yd = dep[i_dep]["y_end"] - dep[i_dep]["y_start"]
            zd = dep[i_dep]["z_end"] - dep[i_dep]["z_start"]
            dx = sqrt(xd**2 + yd**2 + zd**2)
            dep[i_dep]["dx"] = dx
            dep[i_dep]["x"] = (
                (dep[i_dep]["x_start"] + dep[i_dep]["x_end"]) / 2.
            )
            dep[i_dep]["y"] = (
                (dep[i_dep]["y_start"] + dep[i_dep]["y_end"]) / 2.
            )
            dep[i_dep]["z"] = (
                (dep[i_dep]["z_start"] + dep[i_dep]["z_end"]) / 2.
            )
            dep[i_dep]["t0"] = (
                (dep[i_dep]["t0_start"] + dep[i_dep]["t0_end"]) / 2.
            )
            dep[i_dep]["dEdx"] = dep[i_dep]["dE"] / dx if dx > 0 else 0
            dep[i_dep]["uniqID"] = i_dep
            dep[i_dep]["outsideNDLAr"] = -1
        fd_depos_list.append(dep)
        
        # Dump the trimmed FD deps
        # The deps do not need to be in the segment format required to larnd-sim
        dep_trim = np.empty(event_trim.nEdeps, dtype=depos_dtype)
        for (
            i_dep, (dep_E, start_t, stop_t, start_x, stop_x, start_y, stop_y, start_z, stop_z)
        ) in enumerate(
            zip(
                event_trim.deps_E_MeV,
                event_trim.deps_start_t_us, event_trim.deps_stop_t_us,
                event_trim.fd_deps_start_x_cm_pair_nd_nonecc, event_trim.fd_deps_stop_x_cm_pair_nd_nonecc,
                event_trim.fd_deps_start_y_cm_pair_nd_nonecc, event_trim.fd_deps_stop_y_cm_pair_nd_nonecc,
                event_trim.fd_deps_start_z_cm_pair_nd_nonecc, event_trim.fd_deps_stop_z_cm_pair_nd_nonecc,
            )
        ):
            dep_trim[i_dep]["eventID"] = i_event
            dep_trim[i_dep]["x_start"] = start_x
            dep_trim[i_dep]["y_start"] = start_y
            dep_trim[i_dep]["z_start"] = start_z
            dep_trim[i_dep]["t0_start"] = start_t
            dep_trim[i_dep]["x_end"] = stop_x
            dep_trim[i_dep]["y_end"] = stop_y
            dep_trim[i_dep]["z_end"] = stop_z
            dep_trim[i_dep]["t0_end"] = stop_t
            dep_trim[i_dep]["dE"] = dep_E
            xd = dep_trim[i_dep]["x_end"] - dep_trim[i_dep]["x_start"]
            yd = dep_trim[i_dep]["y_end"] - dep_trim[i_dep]["y_start"]
            zd = dep_trim[i_dep]["z_end"] - dep_trim[i_dep]["z_start"]
            dx = sqrt(xd**2 + yd**2 + zd**2)
            dep_trim[i_dep]["dx"] = dx
            dep_trim[i_dep]["x"] = (
                (dep_trim[i_dep]["x_start"] + dep_trim[i_dep]["x_end"]) / 2.
            )
            dep_trim[i_dep]["y"] = (
                (dep_trim[i_dep]["y_start"] + dep_trim[i_dep]["y_end"]) / 2.
            )
            dep_trim[i_dep]["z"] = (
                (dep_trim[i_dep]["z_start"] + dep_trim[i_dep]["z_end"]) / 2.
            )
            dep_trim[i_dep]["t0"] = (
                (dep_trim[i_dep]["t0_start"] + dep_trim[i_dep]["t0_end"]) / 2.
            )
            dep_trim[i_dep]["dEdx"] = dep_trim[i_dep]["dE"] / dx if dx > 0 else 0
            # same uniqID as the matching deposit in fd_deps / segments (match on eventID + uniqID);
            # older Edepsim_ana outputs have no deps_uniqID branch -> renumber as before
            dep_trim[i_dep]["uniqID"] = event_trim.deps_uniqID[i_dep] if has_trim_uniqID else i_dep
            dep_trim[i_dep]["outsideNDLAr"] = -1
        fd_depos_trim_list.append(dep_trim)
        
        # Dump the FD Ehad energies
        caf_had_true = 0.0
        if param_reco_file is not None:
            prec_event = next(paramrecoTree_itr)
            caf_had_true = getattr(prec_event, "hadTrue", 0.0)
        else:
            prec_event = None

        fd_ehad = np.empty(1, dtype=fd_ehad_dtype)
        fd_ehad["eventID"] = i_event
        fd_ehad["fd_true_had_edep"] = getattr(event, "FD_TrueHadEdep", event.FD_TrueHadEdep) * 0.001
        fd_ehad["fd_true_had_out_edep"] = getattr(event, "FD_TrueHadOutEdep", event.FD_TrueHadOutEdep) * 0.001
        fd_ehad["fd_true_had_cont_edep"] = getattr(event, "FD_TrueHadContEdep", event.FD_TrueHadContEdep) * 0.001
        fd_ehad["fd_true_had_act_edep"] = getattr(event, "FD_TrueHadActEdep", event.FD_TrueHadActEdep) * 0.001
        fd_ehad["fd_true_had_edep_collar"] = getattr(event, "FD_TrueHadEdepCollar", event.FD_TrueHadEdepCollar) * 0.001
        fd_ehad["hadTrue"] = caf_had_true
        fd_ehad_list.append(fd_ehad)
        
        # Dump the trimmed FD Ehad energies
        fd_ehad_trim = np.empty(1, dtype=fd_ehad_dtype)
        fd_ehad_trim["eventID"] = i_event
        fd_ehad_trim["fd_true_had_edep"] = getattr(event_trim, "FD_TrueHadEdep", event_trim.FD_TrueHadEdep) * 0.001
        fd_ehad_trim["fd_true_had_out_edep"] = getattr(event_trim, "FD_TrueHadOutEdep", event_trim.FD_TrueHadOutEdep) * 0.001
        fd_ehad_trim["fd_true_had_cont_edep"] = getattr(event_trim, "FD_TrueHadContEdep", event_trim.FD_TrueHadContEdep) * 0.001
        fd_ehad_trim["fd_true_had_act_edep"] = getattr(event_trim, "FD_TrueHadActEdep", event_trim.FD_TrueHadActEdep) * 0.001
        fd_ehad_trim["fd_true_had_edep_collar"] = getattr(event_trim, "FD_TrueHadEdepCollar", event_trim.FD_TrueHadEdepCollar) * 0.001
        fd_ehad_trim["hadTrue"] = caf_had_true
        fd_ehad_list_trim.append(fd_ehad_trim)

        # Dump the FD deposits of the same event in the lepton-swapped run, for EVERY written event
        # (same eventIDs as fd_deps): events with a muon as primary lepton were swapped (mu -> e), the
        # others (NC, nue CC, ...) went through the swap unchanged. Same entry as input_file (same CAF
        # event list); Edepsim_ana.py --fixed_throws_file gave it the same ND throw and FD vertex.
        # A misaligned or differently thrown entry would break the pairing: stop instead of skipping.
        if electron_file is not None:
            electronTree.GetEntry(i_event)
            ev_e = electronTree
            if not ev_e.nd_fd_throws_passed:
                raise ValueError("event {}: throws failed in {} but passed in {}".format(
                    i_event, electron_file, input_file))
            for br in ("larbath_vtx_cm", "nd_vtx_cm_nonecc", "fd_vtx_cm_pair_nd_nonecc"):
                v_e = [getattr(ev_e, br)[k] for k in range(3)]
                v_mu = [getattr(event, br)[k] for k in range(3)]
                if not np.allclose(v_e, v_mu, rtol=0, atol=0.01 if br == "larbath_vtx_cm" else 0):
                    raise ValueError("event {}: {} {} in {} != {} in {}".format(
                        i_event, br, v_e, electron_file, v_mu, input_file))
            if ev_e.nd_throw_rot_rad != event.nd_throw_rot_rad:
                raise ValueError("event {}: nd_throw_rot_rad {} in {} != {} in {}".format(
                    i_event, ev_e.nd_throw_rot_rad, electron_file, event.nd_throw_rot_rad, input_file))
            # expected lepton: mu -> e for the swapped events, unchanged otherwise (lepton_swap_rootracker.py)
            lep_pdg_mu = int(event.Genie_final_lep_pdg)
            lep_pdg_e = int(ev_e.Genie_final_lep_pdg)
            lep_pdg_exp = {13: 11, -13: -11}.get(lep_pdg_mu, lep_pdg_mu)
            if lep_pdg_e != lep_pdg_exp:
                print("WARNING: event {}: final-state lepton in {} is {}, expected {} (original {})".format(
                    i_event, electron_file, lep_pdg_e, lep_pdg_exp, lep_pdg_mu))
                n_ele_pdg_mismatch += 1
            dep_e = fd_deps_from_event(ev_e, i_event)
            if not len(dep_e):
                print("WARNING: event {}: no deposits in {}: eventID missing from fd_deps_electron".format(
                    i_event, electron_file))
            electron_lists["fd_deps_electron"].append(dep_e)
            # GENIE primaries and final-state lepton of the swapped event (from the GENIE copy in the
            # swapped edep-sim file), and its FD hadronic deposited energy (deposits not from the
            # primary lepton and its descendants). hadTrue from the CAF of the original event: same hadrons.
            electron_lists["primaries_electron"].append(primaries_from_event(ev_e, i_event))
            electron_lists["lepton_electron"].append(lepton_fd_from_event(ev_e, i_event))
            electron_lists["fd_ehad_electron"].append(fd_ehad_from_event(ev_e, i_event, caf_had_true))
            n_ele_written += 1
            n_ele_swapped += int(abs(lep_pdg_mu) == 13)

        # Dump genie primaries
        primaries = np.empty(event.Genie_nParts, dtype=primaries_dtype)
        for i_prim, (pdg, p0, p1, p2, p3) in enumerate(
            zip(
                event.GenieParts_pdg,
                event.GenieParts_p0_MeV, event.GenieParts_p1_MeV,
                event.GenieParts_p2_MeV, event.GenieParts_p3_MeV
            )
        ):
            primaries[i_prim]["eventID"] = i_event
            primaries[i_prim]["pdg"] = pdg
            primaries[i_prim]["p0_MeV"] = p0
            primaries[i_prim]["p1_MeV"] = p1
            primaries[i_prim]["p2_MeV"] = p2
            primaries[i_prim]["p3_MeV"] = p3
        primaries_list.append(primaries)

        # Dump lepton kinematic at point of exiting ND-LAr
        lepton = np.empty(1, dtype=lepton_dtype)
        lepton["eventID"] = i_event
        lepton["pdg"] = event.Genie_final_lep_pdg
        lepton["p0_MeV"] = event.Genie_final_lep_p0_MeV
        lepton["p1_MeV"] = event.Genie_final_lep_p1_MeV
        lepton["p2_MeV"] = event.Genie_final_lep_p2_MeV
        lepton["p3_MeV"] = event.Genie_final_lep_p3_MeV
        lepton["nn_lep_contained_prob"] = event.nd_lep_contained_prob_nonecc
        lepton["nn_lep_tracker_prob"] = event.nd_lep_tracker_prob_nonecc
        lepton["lep_ke_outside_ndlar_MeV"] = event.nd_lep_ke_MeV_exit_ndlar_nonecc
        lepton_list.append(lepton)

        # Dump ND param reco results if provided
        if param_reco_file is not None:
            if prec_event is None:
                prec_event = next(paramrecoTree_itr)
            prec = np.empty(1, dtype=paramreco_dtype)
            nd_ehad_prec = np.empty(1, dtype=nd_ehad_dtype)
            prec["eventID"] = i_event
            prec["cafTree_event"] = prec_event.event
            prec["isFHC"] = prec_event.isFHC
            prec["isCC"] = prec_event.isCC
            prec["nuPDG"] = prec_event.nuPDG
            prec["NuMomX"] = prec_event.NuMomX
            prec["NuMomY"] = prec_event.NuMomY
            prec["NuMomZ"] = prec_event.NuMomZ
            prec["Ev"] = prec_event.Ev
            prec["mode"] = prec_event.mode
            prec["LepPDG"] = prec_event.LepPDG
            prec["LepMomX"] = prec_event.LepMomX
            prec["LepMomY"] = prec_event.LepMomY
            prec["LepMomZ"] = prec_event.LepMomZ
            prec["LepE"] = prec_event.LepE
            prec["LepNuAngle"] = prec_event.LepNuAngle
            prec["Q2"] = prec_event.Q2
            prec["W"] = prec_event.W
            prec["X"] = prec_event.X
            prec["Y"] = prec_event.Y
            prec["nFSP"] = prec_event.nFSP
            prec["nP"] = prec_event.nP
            prec["nN"] = prec_event.nN
            prec["nipip"] = prec_event.nipip
            prec["nipim"] = prec_event.nipim
            prec["nipi0"] = prec_event.nipi0
            prec["nikp"] = prec_event.nikp
            prec["nikm"] = prec_event.nikm
            prec["nik0"] = prec_event.nik0
            prec["niem"] = prec_event.niem
            prec["niother"] = prec_event.niother
            prec["nNucleus"] = prec_event.nNucleus
            prec["nUNKNOWN"] = prec_event.nUNKNOWN
            prec["eP_ke"] = prec_event.eP_ke
            prec["eN_ke"] = prec_event.eN_ke
            prec["ePip_ke"] = prec_event.ePip_ke
            prec["ePim_ke"] = prec_event.ePim_ke
            prec["ePi0_ke"] = prec_event.ePi0_ke
            prec["eOther_ke"] = prec_event.eOther_ke
            prec["ND_Ehad_reco"] = prec_event.Ehad_reco
            prec["ND_Ehad_reco_nopile"] = prec_event.Ehad_reco_nopile
            prec["ND_eRecoP"] = prec_event.ND_eRecoP
            prec["ND_eRecoN"] = prec_event.ND_eRecoN
            prec["ND_eRecoPip"] = prec_event.ND_eRecoPip
            prec["ND_eRecoPim"] = prec_event.ND_eRecoPim
            prec["ND_eRecoPi0"] = prec_event.ND_eRecoPi0
            prec["ND_eRecoOther"] = prec_event.ND_eRecoOther
            prec["pileup_energy"] = prec_event.pileup_energy
            prec["det_x"] = prec_event.det_x
            prec["vtx_x"] = prec_event.vtx_x
            prec["vtx_y"] = prec_event.vtx_y
            prec["vtx_z"] = prec_event.vtx_z
            prec["Ev_reco"] = prec_event.Ev_reco
            prec["Elep_reco"] = prec_event.Elep_reco
            prec["theta_reco"] = prec_event.theta_reco
            prec["reco_numu"] = prec_event.reco_numu
            prec["reco_nue"] = prec_event.reco_nue
            prec["reco_nc"] = prec_event.reco_nc
            prec["reco_q"] = prec_event.reco_q
            prec["muon_contained"] = prec_event.muon_contained
            prec["muon_tracker"] = prec_event.muon_tracker
            prec["muon_ecal"] = prec_event.muon_ecal
            prec["muon_exit"] = prec_event.muon_exit
            prec["reco_lepton_pdg"] = prec_event.reco_lepton_pdg
            prec["muon_endpoint_x"] = prec_event.muon_endpoint[0]
            prec["muon_endpoint_y"] = prec_event.muon_endpoint[1]
            prec["muon_endpoint_z"] = prec_event.muon_endpoint[2]
            prec["Ehad_veto"] = prec_event.Ehad_veto
            
            nd_ehad_prec["eventID"] = i_event
            nd_ehad_prec["nd_true_had_edep"] = getattr(prec_event, "ND_TrueHadEdep", prec_event.ND_TrueHadEdep)
            nd_ehad_prec["nd_true_had_out_edep"] = getattr(prec_event, "ND_TrueHadOutEdep", prec_event.ND_TrueHadOutEdep)
            nd_ehad_prec["nd_true_had_cont_edep"] = getattr(prec_event, "ND_TrueHadContEdep", prec_event.ND_TrueHadContEdep)
            nd_ehad_prec["nd_true_had_act_edep"] = getattr(prec_event, "ND_TrueHadActEdep", prec_event.ND_TrueHadActEdep)
            nd_ehad_prec["hadTrue"] = getattr(prec_event, "hadTrue", 0.0)
            
            param_reco_list.append(prec)
            nd_ehad_list.append(nd_ehad_prec)

        # Save the individual particles' reco quantities if param reco provided
        if param_reco_file is not None:
            reco_primaries = np.empty(prec_event.nFSP, dtype=paramreco_part_dtype)            
            for i_prim, (pdg, E, px, py, pz, trkLen, trkFrontdEdX, trkEnddEdX, 
                trkEndpointBall, trkCalo) in enumerate(
                zip(
                    prec_event.fsPdg, 
                    prec_event.fsE, prec_event.fsPx, prec_event.fsPy, prec_event.fsPz,
                    prec_event.fsTrkLen, prec_event.fsTrkFrontdEdX, prec_event.fsTrkEnddEdX, 
                    prec_event.fsTrkEndpointBall, prec_event.fsTrkCalo
                )
            ):
                reco_primaries[i_prim]["eventID"] = i_event
                reco_primaries[i_prim]["partID"] = i_prim
                reco_primaries[i_prim]["RecoPdg"] = pdg
                reco_primaries[i_prim]["RecoE"] = E
                reco_primaries[i_prim]["RecoPx"] = px
                reco_primaries[i_prim]["RecoPy"] = py
                reco_primaries[i_prim]["RecoPz"] = pz
                reco_primaries[i_prim]["RecoTrkLen"] = trkLen
                reco_primaries[i_prim]["RecoTrkFrontdEdX"] = trkFrontdEdX
                reco_primaries[i_prim]["RecoTrkEnddEdX"] = trkEnddEdX
                reco_primaries[i_prim]["RecoTrkEndpointBall"] = trkEndpointBall
                reco_primaries[i_prim]["RecoTrkCalo"] = trkCalo
            param_reco_part_list.append(reco_primaries)

    # save any lingering data not written to file
    updateHDF5File(
        output_file,
        np.concatenate(segments_list, axis=0) if segments_list else np.empty((0,)),
        np.concatenate(vertices_list, axis=0) if vertices_list else np.empty((0,)),
        np.concatenate(fd_depos_list, axis=0) if fd_depos_list else np.empty((0,)),
        np.concatenate(fd_depos_trim_list, axis=0) if fd_depos_trim_list else np.empty((0,)),
        np.concatenate(fd_vertices_list, axis=0) if fd_vertices_list else np.empty((0,)),
        np.concatenate(fd_ehad_list, axis=0) if fd_ehad_list else np.empty((0,)),
        np.concatenate(fd_ehad_list_trim, axis=0) if fd_ehad_list_trim else np.empty((0,)),
        np.concatenate(nd_ehad_list, axis=0) if nd_ehad_list else np.empty((0,)),
        np.concatenate(param_reco_list, axis=0) if param_reco_list else np.empty((0,)),
        np.concatenate(param_reco_part_list, axis=0) if param_reco_part_list else np.empty((0,)),
        np.concatenate(primaries_list, axis=0) if primaries_list else np.empty((0,)),
        np.concatenate(lepton_list, axis=0) if lepton_list else np.empty((0,)),
        {name: np.concatenate(l, axis=0) for name, l in electron_lists.items() if l})

    if electron_file is not None:
        print("fd_deps_electron: {} events written ({} swapped mu -> e, {} unchanged), {} with unexpected lepton pdg".format(
            n_ele_written, n_ele_swapped, n_ele_written - n_ele_swapped, n_ele_pdg_mismatch))

if __name__ == "__main__":
    fire.Fire(dump)

