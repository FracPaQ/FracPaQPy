# Development commands, using uv (https://docs.astral.sh/uv/).
# Windows has no make: run the uv commands directly (see README.txt).

.PHONY: install test build clean

install:
	uv sync

test:
	QT_QPA_PLATFORM=offscreen uv run pytest -q

build:
	uv build

clean:
	rm -rf dist build .pytest_cache
