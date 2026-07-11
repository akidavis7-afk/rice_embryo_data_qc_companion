FROM python:3.12-slim

ENV PYTHONDONTWRITEBYTECODE=1     PYTHONUNBUFFERED=1     MPLBACKEND=Agg

WORKDIR /app

COPY requirements.txt pyproject.toml README.md ./
COPY src ./src

RUN python -m pip install --upgrade pip     && python -m pip install --no-cache-dir -r requirements.txt     && python -m pip install --no-cache-dir -e .

COPY . .

CMD ["python", "run.py", "demo", "--config", "configs/demo.yaml", "--data-dir", "data", "--output-dir", "results/demo"]
