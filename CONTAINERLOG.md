# Docker Hub Versions

Images are at https://hub.docker.com/r/atpoint/atac_chip_preprocess.
Since v1.3.0 they are built, tested and pushed by a [GitHub action](.github/workflows/container.yml) when `Dockerfile` or `environment.yml` change on `dev`.
The action also sets the new version in `nextflow.config` and adds an entry here, with the commit message of the change.

**v1.3.0:**
- Build the container with micromamba and pinned versions, resulting in a smaller image (386e131)

**v1.2.0:**
- update all software versions and run `conda clean` to decrease total image size 

**v1.1.1:**  
- added bc to apt-install as even these most basic elements seem to be missing in the mambaforge base image -__-  

**v1.1.0:**  
- added multiqc

**v1.0.0:**  
- first commit
