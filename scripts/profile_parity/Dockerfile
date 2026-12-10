# Runs the original sysbio-curie/PROFILE simulation script and its Linux MaBoSS
# binary (x86-64 only). See generate_reference.py.
FROM debian@sha256:e67eeead736ff7bbe258ef088bff683635c561b1fcfefad0806c1df4ab49ce0e
RUN apt-get update \
 && apt-get install -y --no-install-recommends python3 python3-pandas python3-numpy perl r-base-core r-cran-optparse \
 && rm -rf /var/lib/apt/lists/*
