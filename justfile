root := justfile_directory()

# Full pipeline: format, build plugins, compile docs
all: fmt build-plugins compile-docs

# Run all formatters
fmt: fmt-typst fmt-rust fmt-toml

# Build all WASM plugins. Cargo reads the SIMD flags in `.cargo/config.toml` only
# when it runs from the plugin's directory.
build-plugins: setup-wasm build-tree build-alignment build-genome-map build-rna-structure

# Run the tests of all plugins. Running from the root skips the `.cargo/config.toml`
# of each plugin, so the tests are built for the host instead of WASM.
test:
    fd 'Cargo.toml$' -x cargo test --manifest-path {}

# Compile all documentation
compile-docs: compile-manual-pdf compile-assets

# Format all Typst files
fmt-typst:
    typstyle -v -i .

# Format all Rust code
fmt-rust:
    fd 'Cargo.toml$' -x cargo fmt -v --manifest-path {}

# Format all TOML files
fmt-toml:
    tombi format .

# Install WASM target
setup-wasm:
    rustup target list --installed | grep -q wasm32-unknown-unknown || rustup target add wasm32-unknown-unknown

# Build tree plugin
build-tree: setup-wasm
    cd plugins/tree && cargo build --release --target wasm32-unknown-unknown
    cp plugins/tree/target/wasm32-unknown-unknown/release/tree.wasm src/tree/tree.wasm

# Build alignment plugin
build-alignment: setup-wasm
    cd plugins/alignment && cargo build --release --target wasm32-unknown-unknown
    cp plugins/alignment/target/wasm32-unknown-unknown/release/seq_align.wasm src/alignment/alignment.wasm

# Build genome-map plugin
build-genome-map: setup-wasm
    cd plugins/genome_map && cargo build --release --target wasm32-unknown-unknown
    cp plugins/genome_map/target/wasm32-unknown-unknown/release/genome_map.wasm src/genome_map/genome_map.wasm

# Build RNA secondary structure plugin
build-rna-structure: setup-wasm
    cd plugins/rna_structure && cargo build --release --target wasm32-unknown-unknown
    cp plugins/rna_structure/target/wasm32-unknown-unknown/release/rna_structure.wasm src/rna_structure/rna_structure.wasm

# Compile the manual PDF
[working-directory: root]
compile-manual-pdf: fmt build-plugins
    typst compile --root {{root}} docs/manual.typ docs/manual.pdf

# Compile all example assets
compile-assets: (_compile-assets "light") (_compile-assets "dark")

# Compile the example assets for a single theme
[working-directory: root]
_compile-assets theme: fmt build-plugins
    fd '_example\.typ$' docs -x typst compile --root {{root}} {} docs/svgs/{/.}_{{theme}}.svg --format svg --input theme={{theme}}
