#!/bin/bash
# Copy each rendered output file to the directory containing its source .qmd.
# QUARTO_PROJECT_OUTPUT_FILES is a newline-separated list of rendered output paths.
if [ -n "$QUARTO_PROJECT_OUTPUT_FILES" ]; then
    while IFS= read -r src; do
        if [ -f "$src" ]; then
            base="${src##*/}"
            stem="${base%.*}"
            qmd=$(find "$QUARTO_PROJECT_DIR" -name "${stem}.qmd" -not -path "*/renv/*" 2>/dev/null | head -1)
            if [ -n "$qmd" ]; then
                cp "$src" "$(dirname "$qmd")/$base"
            else
                cp "$src" "$QUARTO_PROJECT_DIR/$base"
            fi
        fi
    done <<< "$QUARTO_PROJECT_OUTPUT_FILES"
fi
