#!/bin/bash
# Copy rendered output files from Positron's temp dir back to the project root.
# QUARTO_PROJECT_OUTPUT_FILES is a newline-separated list of rendered output paths.
if [ -n "$QUARTO_PROJECT_OUTPUT_FILES" ]; then
    while IFS= read -r src; do
        [ -f "$src" ] && cp "$src" "$QUARTO_PROJECT_DIR/$(basename "$src")"
    done <<< "$QUARTO_PROJECT_OUTPUT_FILES"
fi
