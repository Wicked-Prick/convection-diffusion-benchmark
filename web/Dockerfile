FROM node:24-bookworm-slim
WORKDIR /app
COPY package*.json ./
RUN npm ci
COPY . .
RUN npm test && npm run build
USER node
ENV HOST=0.0.0.0
CMD ["node","server.mjs"]
