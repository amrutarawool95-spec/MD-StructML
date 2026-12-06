import os
import tempfile
from pathlib import Path

import mdtraj as md
import numpy as np

from fastapi import (
    FastAPI,
    File,
    Form,
    UploadFile,
    HTTPException
)

from fastapi.middleware.cors import CORSMiddleware

from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score


app = FastAPI(
    title="MD-StructML Analysis API",
    version="2.0.0"
)

app.add_middleware(
    CORSMiddleware,
    allow_origins=os.getenv(
        "CORS_ORIGINS", "*"
    ).split(","),
    allow_credentials=False,
    allow_methods=["*"],
    allow_headers=["*"]
)


@app.get("/")
def health():
    return {
        "service": "MD-StructML",
        "status": "ready"
    }


def analyze_trajectory(
    topology_path,
    trajectory_path,
    stride=1
):

    # Load molecular trajectory
    traj = md.load(
        trajectory_path,
        top=topology_path,
        stride=stride
    )

    if traj.n_frames < 4:
        raise ValueError(
            "At least four trajectory frames are required."
        )

    # Select alpha-carbon atoms from protein
    ca_atoms = traj.topology.select(
        "protein and name CA"
    )

    if len(ca_atoms) < 3:
        raise ValueError(
            "Insufficient protein CA atoms."
        )

    # Align all frames using the first frame
    traj.superpose(
        traj,
        0,
        atom_indices=ca_atoms,
        ref_atom_indices=ca_atoms
    )

    # Time conversion: ps to ns
    times = np.asarray(traj.time, dtype=float) / 1000.0

    # --------------------------------
    # 1. RMSD
    # --------------------------------

    rmsd = md.rmsd(
        traj,
        traj,
        0,
        atom_indices=ca_atoms
    ) * 10.0

    # --------------------------------
    # 2. RMSF
    # --------------------------------

    rmsf_values = md.rmsf(
        traj,
        traj,
        0,
        atom_indices=ca_atoms
    ) * 10.0

    selected_residues = [
        traj.topology.atom(int(i)).residue
        for i in ca_atoms
    ]

    rmsf_results = []

    for residue, value in zip(
        selected_residues,
        rmsf_values
    ):

        rmsf_results.append({
            "residue": int(residue.index + 1),
            "rmsf_A": float(value)
        })

    # --------------------------------
    # 3. Radius of gyration
    # --------------------------------

    rg = md.compute_rg(traj)

    # MDTraj returns nm.
    # Keep nm consistently.

    # --------------------------------
    # 4. Solvent accessible surface area
    # --------------------------------

    sasa = md.shrake_rupley(
        traj,
        mode="atom"
    )

    sasa_total = np.sum(
        sasa,
        axis=1
    )

    # MDTraj returns nm^2.

    # --------------------------------
    # 5. Hydrogen bonds
    # --------------------------------

    hydrogen_bonds = md.wernet_nilsson(
        traj
    )

    hbond_counts = np.array([
        len(frame_bonds)
        for frame_bonds in hydrogen_bonds
    ])

    # --------------------------------
    # 6. PCA
    # --------------------------------

    coordinates = traj.xyz[
        :, ca_atoms, :
    ].reshape(traj.n_frames, -1)

    pca_model = PCA(
        n_components=2
    )

    pca_coordinates = pca_model.fit_transform(
        coordinates
    )

    # --------------------------------
    # 7. K-means clustering
    # --------------------------------

    n_clusters = min(
        3,
        traj.n_frames // 2
    )

    if n_clusters < 2:
        raise ValueError(
            "Insufficient frames for clustering."
        )

    clustering = KMeans(
        n_clusters=n_clusters,
        random_state=42,
        n_init=20
    )

    cluster_labels = clustering.fit_predict(
        pca_coordinates
    )

    # --------------------------------
    # 8. Silhouette score
    # --------------------------------

    silhouette = None

    if (
        len(np.unique(cluster_labels)) > 1
        and len(np.unique(cluster_labels))
        < len(cluster_labels)
    ):

        silhouette = float(
            silhouette_score(
                pca_coordinates,
                cluster_labels
            )
        )

    # --------------------------------
    # 9. Frame-level results
    # --------------------------------

    metrics = []

    for i in range(traj.n_frames):

        metrics.append({
            "time_ns": float(times[i]),
            "rmsd_A": float(rmsd[i]),
            "rg_nm": float(rg[i]),
            "sasa_nm2": float(sasa_total[i]),
            "hbonds": int(hbond_counts[i])
        })

    # --------------------------------
    # 10. PCA coordinates and clusters
    # --------------------------------

    pca_results = []

    for i in range(traj.n_frames):

        pca_results.append({

            "pc1": float(
                pca_coordinates[i, 0]
            ),

            "pc2": float(
                pca_coordinates[i, 1]
            ),

            "cluster": int(
                cluster_labels[i]
            )

        })

    # --------------------------------
    # 11. Summary statistics
    # --------------------------------

    summary = {

        "mean_rmsd_A": float(
            np.mean(rmsd)
        ),

        "mean_rg_nm": float(
            np.mean(rg)
        ),

        "mean_sasa_nm2": float(
            np.mean(sasa_total)
        ),

        "mean_hbonds": float(
            np.mean(hbond_counts)
        ),

        "silhouette": silhouette

    }

    # --------------------------------
    # 12. Scientific interpretation notes
    # --------------------------------

    interpretation = [

        "RMSD measures global structural deviation after alignment to the first analyzed frame.",

        "RMSF measures positional fluctuations of selected CA atoms after structural alignment.",

        "Radius of gyration describes overall protein compactness.",

        "SASA measures solvent-accessible molecular surface area.",

        "Hydrogen-bond counts are based on MDTraj geometric detection.",

        "PCA describes dominant directions of positional variation.",

        "K-means identifies exploratory conformational groups in the first two PCA dimensions.",

        "Silhouette score measures separation in the PCA representation and does not establish biological significance."

    ]

    return {

        "source": "Computed from uploaded molecular trajectory",

        "n_frames": int(traj.n_frames),

        "metrics": metrics,

        "rmsf": rmsf_results,

        "pca": pca_results,

        "summary": summary,

        "interpretation": interpretation,

        "metadata": {

            "stride": int(stride),

            "atom_selection": "protein and name CA",

            "alignment_reference": "first analyzed frame",

            "pca_explained_variance_ratio": (
                pca_model.explained_variance_ratio_.tolist()
            ),

            "n_clusters": int(n_clusters),

            "cluster_method": "KMeans",

            "units": {
                "distance": "angstrom",
                "radius_of_gyration": "nm",
                "sasa": "nm^2"
            }

        }

    }


@app.post("/analyze")
async def analyze_endpoint(

    topology: UploadFile = File(...),

    trajectory: UploadFile = File(...),

    stride: int = Form(1)

):

    if stride < 1 or stride > 1000:

        raise HTTPException(
            status_code=400,
            detail="Stride must be between 1 and 1000."
        )

    top_suffix = Path(
        topology.filename or ""
    ).suffix.lower()

    traj_suffix = Path(
        trajectory.filename or ""
    ).suffix.lower()

    if top_suffix not in [".pdb", ".gro"]:

        raise HTTPException(
            status_code=400,
            detail="Use PDB or GRO topology."
        )

    if traj_suffix not in [".xtc", ".trr", ".dcd"]:

        raise HTTPException(
            status_code=400,
            detail="Use XTC, TRR or DCD trajectory."
        )

    max_bytes = int(
        os.getenv("MAX_UPLOAD_MB", "500")
    ) * 1024 * 1024

    with tempfile.TemporaryDirectory() as tmp:

        top_path = Path(tmp) / (
            "topology" + top_suffix
        )

        traj_path = Path(tmp) / (
            "trajectory" + traj_suffix
        )

        for upload, destination in [

            (topology, top_path),

            (trajectory, traj_path)

        ]:

            size = 0

            with destination.open("wb") as output:

                while True:

                    chunk = await upload.read(
                        1024 * 1024
                    )

                    if not chunk:
                        break

                    size += len(chunk)

                    if size > max_bytes:

                        raise HTTPException(
                            status_code=413,
                            detail="Upload exceeds file size limit."
                        )

                    output.write(chunk)

        try:

            return analyze_trajectory(
                str(top_path),
                str(traj_path),
                stride
            )

        except Exception as error:

            raise HTTPException(
                status_code=422,
                detail=str(error)
            )
          
