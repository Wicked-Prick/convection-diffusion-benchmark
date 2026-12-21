FROM node:24-bookworm-slim AS build
WORKDIR /app
COPY package*.json ./
RUN --mount=type=secret,id=npm_ca \
    if [ -f /run/secrets/npm_ca ]; then export NODE_EXTRA_CA_CERTS=/run/secrets/npm_ca; fi && \
    npm ci --no-audit --no-fund
COPY . .
RUN npm test && node --test refinement/sample.test.mjs refinement/method.test.mjs refinement/step-*.test.mjs paired/*.test.mjs && npm run build && node --test hotspot/*.test.mjs && npm prune --omit=dev --no-audit --no-fund

FROM node:24-bookworm-slim AS runtime
WORKDIR /app
COPY --from=build --chown=node:node /app/node_modules ./node_modules
COPY --from=build --chown=node:node /app/dist ./dist
COPY --chown=node:node package.json *.mjs solver.ts step.ts cases.ts ./
COPY --chown=node:node migrations ./migrations
COPY --chown=node:node paired/budget.mjs paired/numerics.ts paired/plan.mjs paired/protocol.mjs paired/runs.mjs ./paired/
COPY --chown=node:node hotspot/protocol.mjs hotspot/reference.mjs hotspot/runs.mjs hotspot/scenario.json hotspot/field-protocol.mjs hotspot/field-runs.mjs hotspot/field-reference.mjs hotspot/field-solver.mjs ./hotspot/
COPY --from=build --chown=node:node /app/hotspot/output/reference.json /app/hotspot/output/fields.json ./hotspot/output/
COPY --chown=node:node refinement/sample-*.mjs refinement/method-check.mjs ./refinement/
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
COPY step.ts solver.ts cases.ts ./
COPY refinement/study.py refinement/
RUN --network=none python -B refinement/study.py /study/output --workers 2

FROM runtime AS samples
COPY --from=reference --chown=node:node /study/output/profiles.csv /app/refinement/profiles.csv

FROM runtime AS default
