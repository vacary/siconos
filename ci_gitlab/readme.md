# Continuous integration setup
[[_TOC_]]

## Driving the continuous integration process

The behavior of the CI (which jobs are created and launched) depends on the content of the last commit message and on the targeted branch as summarized in the table below.

Job type are:

* [A] Those to **Prepare docker images**: jobs used to build and save docker images with all the dependencies required to install siconos.

    * Docker images are saved in the project registry, in 'sources',  see https://gricad-gitlab.univ-grenoble-alpes.fr/nonsmooth/siconos/container_registry.
    * The images are built from Dockerfiles saved in [ci_gitlab/dockerfiles](./ci_gitlab/dockerfiles)

* [B] Those to configure, build or test Siconos

    * They are executed on one of the images saved in the registry.
    * Build and tests results are published on [siconos-dashboard](http://siconos-dashboard.univ-grenoble-alpes.fr:8080/index.php?project=siconos).

* [C] Those to generate a docker image with a fully functionnal install of Siconos.

    * Based on the results of a previous job of type [B]
    * The image is saved in the registry, https://gricad-gitlab.univ-grenoble-alpes.fr/nonsmooth/siconos/
    * The image is usually named siconos-<CI_COMMIT_REF_NAME>-<osname>, eg siconoslab-main


| Commit starts with ...   |  [skip ci]  | [docker-build]                          | [all-jobs] | any other message |
| ---                      |  ------     |----------------                         |---------------------------------------|-------------------|
| push to main           |   :x:       | :white_check_mark: all [A]<br>:white_check_mark: all [B] (debian, ubuntu ...)<br>:white_check_mark: [C] on ubuntu20.04 |useless| :white_check_mark: all [A] <br>:white_check_mark: [C] on ubuntu20.04 |
| push to any other branch |   :x:       | :white_check_mark: all [A]<br>:white_check_mark: [B] on ubuntu20.04<br>:white_check_mark: [C] on ubuntu20.04 | :white_check_mark: all [A] (debian, ubuntu ...)<br>:white_check_mark: [C] on ubuntu20.04 | :white_check_mark: [B] on ubuntu20.04<br>:white_check_mark: [C] on ubuntu20.04|

* "bridge examples" job: when the commit message contains "[with examples], the push will triggered the CI process in siconos-tutorials project and
run all examples with the version of Siconos (MR or branch or main) corresponding to the current push. It will be executed on the docker image
built and saved during the current CI pipeline (named siconos-<branch-name> and saved in siconos-tutorials registries).

* Some jobs are optional and must be started directly by clicking on the little gear next to the job name on gitlab CI interface (e.g. siconos with oce, documentation ...). They look like ![manual_ci.jpg](./manual_ci.jpg)

To check the complete pipeline, see https://gricad-gitlab.univ-grenoble-alpes.fr/nonsmooth/siconos/-/pipelines.

* Ubuntu 26.04 is the default system: jobs `ubuntu26.04-full` and `ubuntu26.04-asan`,
  PETSc image (`ubuntu26.04-petsc`), documentation image (`image4doc`), jupyterlab and siconoslab
  images (used by siconos-tutorials). Its image `sources/ubuntu26.04` has no Fortran compiler.
  Ubuntu 24.04 (long-term support) keeps one release build (`ubuntu24.04-release`).
  `ubuntu26.04:docker-build-manual` rebuilds that image without a "[docker-build]" commit (the jobs
  of that pipeline do not wait for it).
  `DOCKER_BUILD_ARGS` passes extra arguments to the kaniko builds (e.g. another base image of the
  jupyterlab and siconoslab Dockerfiles: `--build-arg DEFAULT_IMAGE=sources/ubuntu24.04`).

* Docker images: all rebuilt with "[docker-build]" in the commit message (any branch) and for tags;
  on main, an image is also rebuilt when one of its files (its Dockerfile directory, the
  requirements or conda environment file it copies, the base image files for jupyterlab,
  image4doc and PETSc) changed since the previous push. On a branch, a new Dockerfile is used only
  with "[docker-build]" (which overwrites the `latest` images used by all branches).

* Configure/build/test/install jobs (`.devel-rules`) run on main, for tags and with "[all-jobs]" in
  the commit message; on the other branches and merge requests, only when a file read by the build
  changed compared to main (list in `ci_gitlab/gitlab-ci-siconos-templates.yml`): a change of the
  documentation sources or of markdown files runs only pre-commit. They are interruptible: a newer
  pipeline on the same branch cancels them (not the docker-build jobs).

* One job per configuration (template `.siconos-ci`): configure, build and tests in a row
  (`ctest_siconos.sh` in mode "all"); the full output is in the artifact `build/siconos-ctest.log`,
  its end in the job log. Only `ubuntu26.04-full` and `with-mechanisms` keep the build tree
  (`.siconos-ci-install`), for `jupyterlab:install` and `mambalab:install`.

* `ubuntu26.04-full` builds and tests all the components in Release mode, mechanisms and vkernel
  included (`config_samples/siconos_ci_full.cmake`; OpenCASCADE of the image, GCC >= 14). The
  tests in its variable `CTEST_EXCLUDED_TESTS` (complete names separated by spaces, read by
  `ctest_driver_install_siconos.cmake`) are not run: vkernel tests that do not match their
  references with GCC 15.

* `ubuntu26.04-asan`: debug build with the strict warnings and the address and undefined
  behaviour sanitizers, without mechanisms and vkernel.

* `with-mechanisms` (micromamba, OpenCASCADE 7.7) runs on main and for tags, on demand elsewhere
  (`.main-or-manual`), as `mambalab:install` which uses its build tree. It is the only job with
  pythonocc, needed by `mechanics/python/tests/test_occ_inertia.py`; without pythonocc, CMake
  leaves this test out.

* ccache: the images have ccache, the driver then configures with `WITH_CCACHE=ON`; GitLab cache
  per job and branch (`ccache-<job>-<branch>`, a new branch starts from the cache of main),
  statistics printed after the build. `CCACHE_SLOPPINESS=pch_defines,time_macros` is needed by
  the precompiled `SiconosConfig.h`.

* Tests run in parallel: `CTEST_PARALLEL_LEVEL` (CI variable) or the number of cores, with
  `OPENBLAS_NUM_THREADS = OMP_NUM_THREADS = 1`.



## CI configuration

The directory [ci_gitlab](./) contains cmake/ctest and script files used in .gitlab-ci.yml
for CI on gricad-gitlab, with:

* [ctest_siconos.sh](./ctest_siconos.sh) is the file call in CI jobs to run ctest (from configure to tests)
* [siconos_conf](../siconos_conf): contains setup files to be used to configure siconos in CI jobs,
as in

```
cmake -DUSER_OPTIONS_FILE=<path-to-siconos>/config_samples/siconos_lite.cmake
```


* [dockerfiles](./dockerfiles): contains directories (with Dockerfiles and some other
required files) used to build Docker images "ready-to-use" for Siconos install.

Examples of usage :

```
# build a docker image named some_name with all required deps for Siconos
docker build -t <some_name> dockerfiles/ubuntu18.04-fclib
```


```
start a docker container based on this image.
docker run -ti some_name /bin/bash
```

All these dockerfiles directories are used on gricad-gitlab to build images used in CI process for Siconos.

The list of already built images is here:
https://gricad-gitlab.univ-grenoble-alpes.fr/nonsmooth/siconos/container_registry

To download and run an image, try for example:

```
docker login gricad-registry.univ-grenoble-alpes.fr/nonsmooth/siconos
docker run -ti gricad-registry.univ-grenoble-alpes.fr/nonsmooth/siconos/ubuntu18.04 /bin/bash
```

## Predefined environment variables

### gitlab-ci

https://docs.gitlab.com/ee/ci/variables/predefined_variables.html

### Travis

https://docs.travis-ci.com/user/environment-variables/#default-environment-variables

# Running locally ...

To (re)-build a docker image locally, try

```
source docker-local.sh <image-name>
```

Replace <image-name> by any name matching a directory in ci_gitlab/dockerfiles, depending on the image you need
(e.g. ubuntu20.04).

This will:

- create a temporary Dockerfile in ./tmp, from the template in ci_gitlab/dockerfiles/<image-name>
- build a docker image using this dockerfile

Then, you can build a container from this image and mount the current siconos repository inside this container:

```
docker run -v $PWD:/home/siconos -ti gricad-registry.univ-grenoble-alpes.fr/nonsmooth/siconos/sources/ubuntu20-04
```

Or upload it to siconos registries on gricad-gitlab:

```
docker push gricad-registry.univ-grenoble-alpes.fr/nonsmooth/siconos/sources/ubuntu20-04
```
