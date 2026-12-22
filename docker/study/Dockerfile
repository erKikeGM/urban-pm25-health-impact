# DALY study analysis environment. Separate from the dashboard image
# (platform/backend/Dockerfile); build it with `make study-build`.
# Both base references are pinned by digest (multi-architecture index digests).

# The rasterio 1.4.4 cp311 aarch64 wheel (1.4.3 has no aarch64 wheel and 1.5
# needs Python 3.12) links its GDAL against the system libexpat.so.1, which
# python:3.11-slim (Debian 13 trixie) does not ship. The Debian libexpat1
# package is taken from the same Debian release on the Docker registry rather
# than from a Debian mirror: its files, its dpkg info files and its dpkg status
# entry, so that `dpkg -s libexpat1` and image scanners see the package.
FROM buildpack-deps:trixie-scm@sha256:4241005cb2c47ea99750627baeb06714f6fde7f01a69ce451d85f8dccf0f5691 AS expat
RUN mkdir -p /out/var/lib/dpkg/info \
    && dpkg-query -L libexpat1 | while read -r f; do if [ -f "$f" ] || [ -L "$f" ]; then echo "$f"; fi; done \
       | tar -cf - -T - | tar -xf - -C /out \
    && cp -a /var/lib/dpkg/info/libexpat1:*.* /out/var/lib/dpkg/info/ \
    && dpkg-query -s libexpat1 > /out/libexpat1.dpkg-status

FROM python:3.11-slim@sha256:e88e9763f943ec1834f992a4b51e0f24500486803e8bc534e5767af9ea65f6ce

COPY --from=expat /out/ /
RUN printf '\n' >> /var/lib/dpkg/status \
    && cat /libexpat1.dpkg-status >> /var/lib/dpkg/status \
    && rm /libexpat1.dpkg-status \
    && dpkg -s libexpat1 > /dev/null \
    && ldconfig

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1 \
    PATH=/opt/study/bin:$PATH

# The study packages go into a virtual environment without pip, so every
# distribution in it comes from the lock and is verified by its sha256 (the base
# image's own site-packages, which already hold packaging, are not used).
# --no-deps makes the lock the complete set, and pip check proves it is consistent.
COPY requirements-study.lock.txt /tmp/requirements-study.lock.txt
RUN python -m venv --without-pip /opt/study \
    && pip --python /opt/study/bin/python install --no-cache-dir --require-hashes --only-binary=:all: --no-deps \
        -r /tmp/requirements-study.lock.txt \
    && pip --python /opt/study/bin/python check \
    && rm /tmp/requirements-study.lock.txt

# Non-root user whose uid and gid match the host user (passed by the Makefile).
ARG STUDY_UID=1000
ARG STUDY_GID=1000
RUN groupadd --gid "${STUDY_GID}" study \
    && useradd --no-log-init --uid "${STUDY_UID}" --gid "${STUDY_GID}" --create-home study
USER study

ENV DALY_DATA_DIR=/data
WORKDIR /work
CMD ["bash"]
