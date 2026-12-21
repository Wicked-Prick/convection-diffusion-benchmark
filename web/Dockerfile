FROM node:24-bookworm-slim AS compiler
WORKDIR /app
RUN --mount=type=secret,id=npm_ca,mode=0444 \
    if [ -f /run/secrets/npm_ca ]; then sed -i 's|http://deb.debian.org|https://deb.debian.org|g' /etc/apt/sources.list.d/debian.sources; fi && \
    if [ -f /run/secrets/npm_ca ]; then export APT_CA="-o Acquire::https::CaInfo=/run/secrets/npm_ca"; fi && \
    apt-get ${APT_CA} update && apt-get ${APT_CA} install -y --no-install-recommends g++ && \
    rm -rf /var/lib/apt/lists/*

COPY package*.json ./
RUN --mount=type=secret,id=npm_ca \
    if [ -f /run/secrets/npm_ca ]; then export NODE_EXTRA_CA_CERTS=/run/secrets/npm_ca; fi && \
    npm ci --no-audit --no-fund

FROM compiler AS build
RUN --mount=type=bind,target=/src \
    cp -R /src/. . && npm run build:native && npm test && \
    node --test native/*.test.mjs refinement/sample.test.mjs refinement/method.test.mjs refinement/step-*.test.mjs paired/*.test.mjs && \
    npm run build && node --test hotspot/*.test.mjs && npm prune --omit=dev --no-audit --no-fund && \
    mkdir -p /runtime/native /runtime/paired /runtime/refinement /runtime/hotspot/output && \
    cp -r node_modules dist migrations package.json api.mjs db.mjs csrf.mjs server.mjs series.mjs prompt.mjs history.mjs samples.mjs validate.mjs cases.ts results.ts field.ts /runtime/ && \
    cp native/powerlaw.node native/run.mjs native/worker.mjs /runtime/native/ && \
    cp paired/budget.mjs paired/measure.ts paired/plan.mjs paired/protocol.mjs paired/runs.mjs /runtime/paired/ && \
    cp refinement/sample-*.mjs refinement/method-check.mjs refinement/step-metrics.ts /runtime/refinement/ && \
    cp hotspot/protocol.mjs hotspot/reference.mjs hotspot/runs.mjs hotspot/scenario.json hotspot/field-protocol.mjs hotspot/field-runs.mjs hotspot/field-reference.mjs hotspot/field-solver.mjs /runtime/hotspot/ && \
    cp hotspot/output/reference.json hotspot/output/fields.json /runtime/hotspot/output/

FROM node:24-bookworm-slim AS runtime
WORKDIR /app
COPY --from=build --chown=node:node /runtime/ ./
USER node
ENV HOST=0.0.0.0
CMD ["node","server.mjs"]


# Only the opt-in sample target needs Python. No secret or external data is copied.
FROM python:3.12-slim-bookworm AS reference
WORKDIR /study
RUN --mount=type=secret,id=npm_ca \
    if [ -f /run/secrets/npm_ca ]; then export PIP_CERT=/run/secrets/npm_ca; fi && \
    pip install --no-cache-dir --only-binary=:all: numpy==2.3.5 scipy==1.17.0
COPY --from=node:24-bookworm-slim /usr/local/bin/node /usr/local/bin/node
COPY step.ts solver.ts cases.ts results.ts ./
COPY refinement/study.py refinement/
RUN --network=none python -B refinement/study.py /study/output --workers 2

FROM runtime AS samples
COPY --from=reference --chown=node:node /study/output/profiles.csv /app/refinement/profiles.csv

FROM runtime AS default
