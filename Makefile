install:
	pip install -e ".[dev]"

build:
	python -m build

test:
	pytest tests/