#!/usr/bin/env bash
# One-time setup: create a free public GCS bucket with CORS for 10-second live dashboard status.json.
set -euo pipefail
export PATH="$HOME/google-cloud-sdk/bin:$PATH"

BUCKET="${STATUS_BUCKET:-gs://pisot-search-status-982643161449}"
REGION="${REGION:-us-central1}"

gcloud storage buckets create "$BUCKET" \
  --location="$REGION" \
  --uniform-bucket-level-access \
  --quiet 2>/dev/null || true

gcloud storage buckets add-iam-policy-binding "$BUCKET" \
  --member=allUsers \
  --role=roles/storage.objectViewer \
  --quiet

cat > /tmp/pisot_cors.json <<'EOF'
[
  {
    "origin": ["*"],
    "method": ["GET", "HEAD"],
    "responseHeader": ["Content-Type", "Cache-Control"],
    "maxAgeSeconds": 10
  }
]
EOF

gcloud storage buckets update "$BUCKET" --cors-file=/tmp/pisot_cors.json --quiet
rm -f /tmp/pisot_cors.json
echo "Ready! Public URL: https://storage.googleapis.com/${BUCKET#gs://}/status.json"
