FROM ghcr.io/astral-sh/uv:python3.12-bookworm-slim

ENV LANG=C.UTF-8 \
  LC_ALL=C.UTF-8 \
  UV_COMPILE_BYTECODE=1 \
  UV_LINK_MODE=copy

WORKDIR /app

# Install dependencies first (cached layer), then the project itself
COPY pyproject.toml uv.lock README.md LICENSE ./

# Allow installing dev dependencies to run tests: --build-arg INSTALL_DEV=true
ARG INSTALL_DEV=false
RUN if [ "$INSTALL_DEV" = "true" ]; then \
      uv sync --frozen --no-install-project; \
    else \
      uv sync --frozen --no-install-project --no-dev; \
    fi

COPY src ./src
COPY tests ./tests
RUN if [ "$INSTALL_DEV" = "true" ]; then \
      uv sync --frozen; \
    else \
      uv sync --frozen --no-dev; \
    fi

ENV PATH="/app/.venv/bin:${PATH}"

WORKDIR /workspace
ENTRYPOINT ["scanmst-simulator"]
