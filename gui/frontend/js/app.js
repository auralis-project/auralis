// Auralis Studio - Main Application

class AuralisApp {
    constructor() {
        this.scene3d = null;
        this.info = null;
        this.room = null;
        this.sources = new Map();
        this.receivers = new Map();
        this.selected = { type: null, name: null };
        this.results = null;
        this.statusPollInterval = null;
        this.charts = {};
        this.materialPickerCallback = null;

        this.init();
    }

    async init() {
        // Initialize 3D scene
        this.scene3d = new Scene3D('viewport');
        this.scene3d.onSelect = (type, name) => this.onSceneSelect(type, name);
        this.scene3d.onCoordChange = (x, y, z) => this.onCoordChange(x, y, z);

        // Bind UI events
        this.bindEvents();

        // Connect to backend
        await this.connectToBackend();
    }

    async connectToBackend() {
        const statusEl = document.getElementById('engine-status');
        try {
            this.info = await API.getInfo();
            statusEl.textContent = 'Connected v' + this.info.auralis.version;
            statusEl.className = 'status-badge connected';
            this.populateDirectivities();
            this.populateMaterialSelects();
            this.setStatus('Connected to Auralis ' + this.info.auralis.version);
        } catch (e) {
            statusEl.textContent = 'Disconnected';
            statusEl.className = 'status-badge error';
            this.setStatus('Failed to connect: ' + e.message);
            // Retry after 3 seconds
            setTimeout(() => this.connectToBackend(), 3000);
        }
    }

    populateDirectivities() {
        const select = document.getElementById('source-directivity');
        if (!this.info) return;
        for (const d of this.info.directivities) {
            if (d === 'omni') continue;
            const opt = document.createElement('option');
            opt.value = d;
            opt.textContent = d.replace(/_/g, ' ').replace(/\b\w/g, c => c.toUpperCase());
            select.appendChild(opt);
        }
    }

    populateMaterialSelects() {
        // This will be populated when the new room dialog opens
    }

    bindEvents() {
        // Header
        document.getElementById('btn-settings').addEventListener('click', () => this.openModal('modal-settings'));

        // Room panel
        document.getElementById('btn-new-room').addEventListener('click', () => this.openNewRoomModal());

        // Source panel
        document.getElementById('btn-add-source').addEventListener('click', () => this.openModal('modal-add-source'));
        document.getElementById('btn-create-source').addEventListener('click', () => this.createSource());

        // Receiver panel
        document.getElementById('btn-add-receiver').addEventListener('click', () => this.openModal('modal-add-receiver'));
        document.getElementById('btn-create-receiver').addEventListener('click', () => this.createReceiver());

        // Room creation
        document.getElementById('btn-create-room').addEventListener('click', () => this.createRoom());

        // Viewport toolbar
        document.getElementById('btn-view-perspective').addEventListener('click', () => this.setView('perspective'));
        document.getElementById('btn-view-top').addEventListener('click', () => this.setView('top'));
        document.getElementById('btn-view-front').addEventListener('click', () => this.setView('front'));
        document.getElementById('btn-view-side').addEventListener('click', () => this.setView('side'));
        document.getElementById('btn-toggle-grid').addEventListener('click', (e) => this.toggleTool(e.target, 'grid'));
        document.getElementById('btn-toggle-axes').addEventListener('click', (e) => this.toggleTool(e.target, 'axes'));
        document.getElementById('btn-reset-camera').addEventListener('click', () => this.scene3d.resetCamera());

        // Tabs
        document.querySelectorAll('.tab-btn').forEach(btn => {
            btn.addEventListener('click', () => this.switchTab(btn.dataset.tab));
        });

        // Simulation
        document.getElementById('sim-mode').addEventListener('change', (e) => {
            document.getElementById('advanced-settings').style.display =
                e.target.value === 'advanced' ? 'block' : 'none';
        });
        document.getElementById('btn-estimate').addEventListener('click', () => this.estimateSimulation());
        document.getElementById('btn-run').addEventListener('click', () => this.runSimulation());

        // Modal close buttons
        document.querySelectorAll('.modal-close, [data-modal-close]').forEach(btn => {
            btn.addEventListener('click', () => {
                const modalId = btn.dataset.modal || btn.dataset.modalClose;
                this.closeModal(modalId);
            });
        });

        // Form tabs in new room modal
        document.querySelectorAll('.form-tab-btn').forEach(btn => {
            btn.addEventListener('click', () => {
                document.querySelectorAll('.form-tab-btn').forEach(b => b.classList.remove('active'));
                document.querySelectorAll('.form-tab-content').forEach(c => c.classList.remove('active'));
                btn.classList.add('active');
                document.getElementById(btn.dataset.form).classList.add('active');
            });
        });

        // Material search
        document.getElementById('material-search').addEventListener('input', (e) => {
            this.searchMaterials(e.target.value);
        });

        // Settings
        document.getElementById('btn-save-settings').addEventListener('click', () => this.saveSettings());

        // Click outside modal to close
        document.querySelectorAll('.modal').forEach(modal => {
            modal.addEventListener('click', (e) => {
                if (e.target === modal) this.closeModal(modal.id);
            });
        });

        // Split walls checkbox updates material list
        document.getElementById('room-split-walls').addEventListener('change', () => {
            this.updateRoomMaterialInputs();
        });
    }

    // ---- Status ----

    setStatus(message) {
        document.getElementById('status-message').textContent = message;
    }

    onCoordChange(x, y, z) {
        document.getElementById('coord-display').textContent =
            `X: ${x.toFixed(2)}  Y: ${y.toFixed(2)}  Z: ${z.toFixed(2)}`;
    }

    // ---- Tabs ----

    switchTab(tabId) {
        document.querySelectorAll('.tab-btn').forEach(b => b.classList.remove('active'));
        document.querySelectorAll('.tab-content').forEach(c => c.classList.remove('active'));
        document.querySelector(`[data-tab="${tabId}"]`).classList.add('active');
        document.getElementById(tabId).classList.add('active');
    }

    // ---- Viewport ----

    setView(view) {
        document.querySelectorAll('#viewport-toolbar .btn-tool').forEach(b => {
            if (b.id.startsWith('btn-view-')) b.classList.remove('active');
        });
        document.getElementById('btn-view-' + view).classList.add('active');
        this.scene3d.setView(view);
    }

    toggleTool(btn, tool) {
        btn.classList.toggle('active');
        const visible = btn.classList.contains('active');
        if (tool === 'grid') this.scene3d.toggleGrid(visible);
        if (tool === 'axes') this.scene3d.toggleAxes(visible);
    }

    // ---- Modals ----

    openModal(modalId) {
        document.getElementById(modalId).classList.add('open');
    }

    closeModal(modalId) {
        document.getElementById(modalId).classList.remove('open');
    }

    // ---- Room ----

    openNewRoomModal() {
        this.updateRoomMaterialInputs();
        this.openModal('modal-new-room');
    }

    updateRoomMaterialInputs() {
        const container = document.getElementById('room-materials-container');
        const splitWalls = document.getElementById('room-split-walls').checked;
        const layers = splitWalls
            ? ['floor', 'ceiling', 'wall_x0', 'wall_x1', 'wall_y0', 'wall_y1']
            : ['floor', 'ceiling', 'walls'];
        const defaults = {
            floor: 'parquet',
            ceiling: 'acoustic_tile',
            walls: 'plaster',
            wall_x0: 'plaster',
            wall_x1: 'plaster',
            wall_y0: 'plaster',
            wall_y1: 'plaster',
        };
        container.innerHTML = '';
        for (const layer of layers) {
            const div = document.createElement('div');
            div.className = 'form-group';
            div.innerHTML = `
                <label>${layer.replace(/_/g, ' ').replace(/\b\w/g, c => c.toUpperCase())}</label>
                <select class="room-material-select" data-layer="${layer}">
                    ${this.info ? this.info.preset_materials.map(m =>
                        `<option value="${m}" ${m === defaults[layer] ? 'selected' : ''}>${m.replace(/_/g, ' ')}</option>`
                    ).join('') : ''}
                </select>
            `;
            container.appendChild(div);
        }
    }

    async createRoom() {
        const activeForm = document.querySelector('.form-tab-content.active');
        try {
            if (activeForm.id === 'form-shoebox') {
                const name = document.getElementById('room-name').value || 'room';
                const lx = parseFloat(document.getElementById('room-lx').value);
                const ly = parseFloat(document.getElementById('room-ly').value);
                const lz = parseFloat(document.getElementById('room-lz').value);
                const splitWalls = document.getElementById('room-split-walls').checked;

                const materials = {};
                document.querySelectorAll('.room-material-select').forEach(sel => {
                    materials[sel.dataset.layer] = sel.value;
                });

                this.setStatus('Creating room...');
                const room = await API.createShoebox({
                    name,
                    size: [lx, ly, lz],
                    origin: [0, 0, 0],
                    materials,
                    split_walls: splitWalls,
                });
                this.onRoomLoaded(room);
                this.closeModal('modal-new-room');
            } else {
                const fileInput = document.getElementById('room-file');
                if (!fileInput.files.length) {
                    alert('Please select an OBJ file');
                    return;
                }
                const name = document.getElementById('import-room-name').value || 'imported';
                this.setStatus('Importing room...');
                const room = await API.importRoom(fileInput.files[0], '{}');
                this.onRoomLoaded(room);
                this.closeModal('modal-new-room');
            }
        } catch (e) {
            alert('Failed to create room: ' + e.message);
            this.setStatus('Error: ' + e.message);
        }
    }

    onRoomLoaded(room) {
        this.room = room;
        this.sources.clear();
        this.receivers.clear();
        this.results = null;
        this.scene3d.setRoom(room);
        this.scene3d.clearSources();
        this.scene3d.clearReceivers();
        this.updateRoomPanel();
        this.updateSourcesPanel();
        this.updateReceiversPanel();
        this.updatePropertiesPanel();
        this.updateRunButton();
        this.setStatus(`Room '${room.name}' loaded: ${room.n_triangles} triangles, ${room.n_vertices} vertices`);
    }

    updateRoomPanel() {
        const el = document.getElementById('room-info');
        if (!this.room) {
            el.innerHTML = '<p class="placeholder">No room loaded</p>';
            return;
        }
        const r = this.room;
        const volumeStr = r.volume !== null ? r.volume.toFixed(1) + ' m&sup3;' : 'N/A (open)';
        let html = `
            <div class="room-stat"><span class="room-stat-label">Name</span><span class="room-stat-value">${r.name}</span></div>
            <div class="room-stat"><span class="room-stat-label">Triangles</span><span class="room-stat-value">${r.n_triangles}</span></div>
            <div class="room-stat"><span class="room-stat-label">Vertices</span><span class="room-stat-value">${r.n_vertices}</span></div>
            <div class="room-stat"><span class="room-stat-label">Area</span><span class="room-stat-value">${r.area.toFixed(1)} m&sup2;</span></div>
            <div class="room-stat"><span class="room-stat-label">Volume</span><span class="room-stat-value">${volumeStr}</span></div>
            <div class="room-stat"><span class="room-stat-label">Closed</span><span class="room-stat-value">${r.is_closed ? 'Yes' : 'No'}</span></div>
        `;
        html += '<div style="margin-top:12px;"><strong style="font-size:11px;color:var(--text-secondary);text-transform:uppercase;">Layers</strong></div>';
        for (const layer of r.layer_names) {
            const mat = r.materials[layer];
            const matName = mat ? (mat.name || 'custom') : 'Not set';
            const matClass = mat ? '' : 'missing';
            const area = r.layer_areas[layer] ? r.layer_areas[layer].toFixed(1) : '0';
            html += `
                <div class="layer-item">
                    <div>
                        <div class="layer-name">${layer}</div>
                        <div style="font-size:10px;color:var(--text-muted);">${area} m&sup2;</div>
                    </div>
                    <span class="layer-material ${matClass}" data-layer="${layer}">${matName}</span>
                </div>
            `;
        }
        el.innerHTML = html;

        // Bind material click events
        el.querySelectorAll('.layer-material').forEach(span => {
            span.addEventListener('click', () => {
                this.openMaterialPicker(span.dataset.layer);
            });
        });
    }

    async openMaterialPicker(layer) {
        this.materialPickerCallback = async (materialId) => {
            try {
                const room = await API.setLayerMaterial(layer, materialId);
                this.room = room;
                this.scene3d.setRoom(room);
                this.updateRoomPanel();
                this.setStatus(`Set ${layer} material to ${materialId}`);
            } catch (e) {
                alert('Failed to set material: ' + e.message);
            }
        };
        document.getElementById('material-search').value = '';
        await this.searchMaterials('');
        this.openModal('modal-material');
    }

    async searchMaterials(query) {
        const listEl = document.getElementById('material-list');
        listEl.innerHTML = '<p class="placeholder">Searching...</p>';
        try {
            const data = await API.getMaterials(query);
            if (!data.materials.length) {
                listEl.innerHTML = '<p class="placeholder">No materials found</p>';
                return;
            }
            listEl.innerHTML = data.materials.map(m => `
                <div class="material-item" data-id="${m.id}">
                    <div>
                        <div class="material-item-name">${m.name}</div>
                        <div class="material-item-category">${m.category || ''}</div>
                    </div>
                    <span class="material-item-lib">${m.library}</span>
                </div>
            `).join('');
            listEl.querySelectorAll('.material-item').forEach(item => {
                item.addEventListener('click', () => {
                    if (this.materialPickerCallback) {
                        this.materialPickerCallback(item.dataset.id);
                    }
                    this.closeModal('modal-material');
                });
            });
        } catch (e) {
            listEl.innerHTML = `<p class="placeholder text-error">Error: ${e.message}</p>`;
        }
    }

    // ---- Sources ----

    async createSource() {
        const name = document.getElementById('source-name').value || 'source' + (this.sources.size + 1);
        const x = parseFloat(document.getElementById('source-x').value);
        const y = parseFloat(document.getElementById('source-y').value);
        const z = parseFloat(document.getElementById('source-z').value);
        const directivity = document.getElementById('source-directivity').value || null;
        const gainDb = parseFloat(document.getElementById('source-gain').value) || 0;
        const spl1m = parseFloat(document.getElementById('source-spl').value) || 94;
        const azimuth = parseFloat(document.getElementById('source-azimuth').value) || 0;
        const elevation = parseFloat(document.getElementById('source-elevation').value) || 0;

        try {
            const src = await API.createSource({
                name,
                position: [x, y, z],
                directivity,
                gain_db: gainDb,
                spl_1m: spl1m,
                azimuth_deg: azimuth,
                elevation_deg: elevation,
            });
            this.sources.set(name, src);
            this.scene3d.addSource(name, src.position, src.directivity);
            this.scene3d.updateSourceOrientation(name, src.forward);
            this.updateSourcesPanel();
            this.updateRunButton();
            this.closeModal('modal-add-source');
            this.setStatus(`Source '${name}' added at (${x}, ${y}, ${z})`);
        } catch (e) {
            alert('Failed to create source: ' + e.message);
        }
    }

    updateSourcesPanel() {
        const el = document.getElementById('sources-list');
        if (this.sources.size === 0) {
            el.innerHTML = '<p class="placeholder">No sources</p>';
            return;
        }
        el.innerHTML = '';
        for (const [name, src] of this.sources) {
            const div = document.createElement('div');
            div.className = 'scene-item' + (this.selected.type === 'source' && this.selected.name === name ? ' selected' : '');
            div.innerHTML = `
                <div class="scene-item-icon source">S</div>
                <div class="scene-item-info">
                    <div class="scene-item-name">${name}</div>
                    <div class="scene-item-pos">(${src.position.map(v => v.toFixed(1)).join(', ')})</div>
                </div>
                <div class="scene-item-actions">
                    <button class="btn-delete" data-name="${name}" title="Delete">&times;</button>
                </div>
            `;
            div.addEventListener('click', (e) => {
                if (e.target.classList.contains('btn-delete')) return;
                this.selectObject('source', name);
            });
            div.querySelector('.btn-delete').addEventListener('click', (e) => {
                e.stopPropagation();
                this.deleteSource(name);
            });
            el.appendChild(div);
        }
    }

    async deleteSource(name) {
        try {
            await API.deleteSource(name);
            this.sources.delete(name);
            this.scene3d.removeSource(name);
            this.updateSourcesPanel();
            this.updateRunButton();
            if (this.selected.type === 'source' && this.selected.name === name) {
                this.selectObject(null, null);
            }
            this.setStatus(`Source '${name}' deleted`);
        } catch (e) {
            alert('Failed to delete source: ' + e.message);
        }
    }

    // ---- Receivers ----

    async createReceiver() {
        const name = document.getElementById('receiver-name').value || 'receiver' + (this.receivers.size + 1);
        const x = parseFloat(document.getElementById('receiver-x').value);
        const y = parseFloat(document.getElementById('receiver-y').value);
        const z = parseFloat(document.getElementById('receiver-z').value);
        const head = document.getElementById('receiver-head').value || null;
        const azimuth = parseFloat(document.getElementById('receiver-azimuth').value) || 0;
        const elevation = parseFloat(document.getElementById('receiver-elevation').value) || 0;

        try {
            const rcv = await API.createReceiver({
                name,
                position: [x, y, z],
                head,
                azimuth_deg: azimuth,
                elevation_deg: elevation,
            });
            this.receivers.set(name, rcv);
            this.scene3d.addReceiver(name, rcv.position, rcv.forward);
            this.updateReceiversPanel();
            this.updateRunButton();
            this.closeModal('modal-add-receiver');
            this.setStatus(`Receiver '${name}' added at (${x}, ${y}, ${z})`);
        } catch (e) {
            alert('Failed to create receiver: ' + e.message);
        }
    }

    updateReceiversPanel() {
        const el = document.getElementById('receivers-list');
        if (this.receivers.size === 0) {
            el.innerHTML = '<p class="placeholder">No receivers</p>';
            return;
        }
        el.innerHTML = '';
        for (const [name, rcv] of this.receivers) {
            const div = document.createElement('div');
            div.className = 'scene-item' + (this.selected.type === 'receiver' && this.selected.name === name ? ' selected' : '');
            div.innerHTML = `
                <div class="scene-item-icon receiver">R</div>
                <div class="scene-item-info">
                    <div class="scene-item-name">${name}</div>
                    <div class="scene-item-pos">(${rcv.position.map(v => v.toFixed(1)).join(', ')})</div>
                </div>
                <div class="scene-item-actions">
                    <button class="btn-delete" data-name="${name}" title="Delete">&times;</button>
                </div>
            `;
            div.addEventListener('click', (e) => {
                if (e.target.classList.contains('btn-delete')) return;
                this.selectObject('receiver', name);
            });
            div.querySelector('.btn-delete').addEventListener('click', (e) => {
                e.stopPropagation();
                this.deleteReceiver(name);
            });
            el.appendChild(div);
        }
    }

    async deleteReceiver(name) {
        try {
            await API.deleteReceiver(name);
            this.receivers.delete(name);
            this.scene3d.removeReceiver(name);
            this.updateReceiversPanel();
            this.updateRunButton();
            if (this.selected.type === 'receiver' && this.selected.name === name) {
                this.selectObject(null, null);
            }
            this.setStatus(`Receiver '${name}' deleted`);
        } catch (e) {
            alert('Failed to delete receiver: ' + e.message);
        }
    }

    // ---- Selection ----

    onSceneSelect(type, name) {
        this.selectObject(type, name);
    }

    selectObject(type, name) {
        this.selected = { type, name };
        this.scene3d.selectObject(type, name);
        this.updateSourcesPanel();
        this.updateReceiversPanel();
        this.updatePropertiesPanel();
    }

    updatePropertiesPanel() {
        const el = document.getElementById('properties-content');
        const { type, name } = this.selected;

        if (!type || !name) {
            el.innerHTML = '<p class="placeholder">Select an object to edit its properties</p>';
            return;
        }

        if (type === 'source' && this.sources.has(name)) {
            const src = this.sources.get(name);
            el.innerHTML = `
                <div class="panel">
                    <div class="panel-header"><h3>Source: ${name}</h3></div>
                    <div class="panel-content">
                        <div class="form-group">
                            <label>Position (m)</label>
                            <div class="form-row-3">
                                <input type="number" id="prop-src-x" value="${src.position[0]}" step="0.1">
                                <input type="number" id="prop-src-y" value="${src.position[1]}" step="0.1">
                                <input type="number" id="prop-src-z" value="${src.position[2]}" step="0.1">
                            </div>
                        </div>
                        <div class="form-group">
                            <label>Directivity</label>
                            <select id="prop-src-directivity">
                                <option value="" ${!src.directivity ? 'selected' : ''}>Omnidirectional</option>
                                ${this.info ? this.info.directivities.filter(d => d !== 'omni').map(d =>
                                    `<option value="${d}" ${src.directivity === d ? 'selected' : ''}>${d.replace(/_/g, ' ')}</option>`
                                ).join('') : ''}
                            </select>
                        </div>
                        <div class="form-row">
                            <div class="form-group">
                                <label>Gain (dB)</label>
                                <input type="number" id="prop-src-gain" value="${src.gain_db}" step="1">
                            </div>
                            <div class="form-group">
                                <label>SPL @ 1m</label>
                                <input type="number" id="prop-src-spl" value="${src.spl_1m}" step="1">
                            </div>
                        </div>
                        <button id="btn-apply-source" class="btn-primary btn-block">Apply Changes</button>
                    </div>
                </div>
            `;
            document.getElementById('btn-apply-source').addEventListener('click', () => this.applySourceChanges(name));
        } else if (type === 'receiver' && this.receivers.has(name)) {
            const rcv = this.receivers.get(name);
            el.innerHTML = `
                <div class="panel">
                    <div class="panel-header"><h3>Receiver: ${name}</h3></div>
                    <div class="panel-content">
                        <div class="form-group">
                            <label>Position (m)</label>
                            <div class="form-row-3">
                                <input type="number" id="prop-rcv-x" value="${rcv.position[0]}" step="0.1">
                                <input type="number" id="prop-rcv-y" value="${rcv.position[1]}" step="0.1">
                                <input type="number" id="prop-rcv-z" value="${rcv.position[2]}" step="0.1">
                            </div>
                        </div>
                        <div class="form-group">
                            <label>Head Model</label>
                            <select id="prop-rcv-head">
                                <option value="" ${!rcv.head ? 'selected' : ''}>Simulation default</option>
                                <option value="model" ${rcv.head === 'model' ? 'selected' : ''}>Model</option>
                                <option value="fabian" ${rcv.head === 'fabian' ? 'selected' : ''}>FABIAN</option>
                            </select>
                        </div>
                        <button id="btn-apply-receiver" class="btn-primary btn-block">Apply Changes</button>
                    </div>
                </div>
            `;
            document.getElementById('btn-apply-receiver').addEventListener('click', () => this.applyReceiverChanges(name));
        }
    }

    async applySourceChanges(name) {
        const x = parseFloat(document.getElementById('prop-src-x').value);
        const y = parseFloat(document.getElementById('prop-src-y').value);
        const z = parseFloat(document.getElementById('prop-src-z').value);
        const directivity = document.getElementById('prop-src-directivity').value || null;
        const gainDb = parseFloat(document.getElementById('prop-src-gain').value) || 0;
        const spl1m = parseFloat(document.getElementById('prop-src-spl').value) || 94;

        try {
            const src = await API.updateSource(name, {
                position: [x, y, z],
                directivity,
                gain_db: gainDb,
                spl_1m: spl1m,
            });
            this.sources.set(name, src);
            this.scene3d.updateSourcePosition(name, src.position);
            this.scene3d.updateSourceOrientation(name, src.forward);
            this.updateSourcesPanel();
            this.setStatus(`Source '${name}' updated`);
        } catch (e) {
            alert('Failed to update source: ' + e.message);
        }
    }

    async applyReceiverChanges(name) {
        const x = parseFloat(document.getElementById('prop-rcv-x').value);
        const y = parseFloat(document.getElementById('prop-rcv-y').value);
        const z = parseFloat(document.getElementById('prop-rcv-z').value);
        const head = document.getElementById('prop-rcv-head').value || null;

        try {
            const rcv = await API.updateReceiver(name, {
                position: [x, y, z],
                head,
            });
            this.receivers.set(name, rcv);
            this.scene3d.updateReceiverPosition(name, rcv.position);
            this.updateReceiversPanel();
            this.setStatus(`Receiver '${name}' updated`);
        } catch (e) {
            alert('Failed to update receiver: ' + e.message);
        }
    }

    // ---- Simulation ----

    updateRunButton() {
        const btn = document.getElementById('btn-run');
        const hasRoom = this.room !== null;
        const hasSources = this.sources.size > 0;
        const hasReceivers = this.receivers.size > 0;
        btn.disabled = !(hasRoom && hasSources && hasReceivers);
    }

    getSimulationParams() {
        const mode = document.getElementById('sim-mode').value;
        const params = {
            room_name: this.room ? this.room.name : 'room',
            mode,
            temperature_c: parseFloat(document.getElementById('sim-temp').value) || 20,
            humidity_percent: parseFloat(document.getElementById('sim-humidity').value) || 50,
            ambisonic_order: parseInt(document.getElementById('sim-ambisonic').value) || 2,
            head: document.getElementById('sim-head').value || 'model',
            engine: {},
        };
        if (mode === 'advanced') {
            const transition = document.getElementById('sim-transition').value;
            const irLength = document.getElementById('sim-ir-length').value;
            if (transition) params.transition_hz = parseFloat(transition);
            if (irLength) params.ir_length = parseFloat(irLength);
        }
        return params;
    }

    async estimateSimulation() {
        const resultEl = document.getElementById('estimate-result');
        resultEl.style.display = 'none';
        try {
            this.setStatus('Preparing simulation for estimate...');
            await API.prepareSimulation(this.getSimulationParams());
            this.setStatus('Estimating...');
            const est = await API.estimateSimulation();
            resultEl.style.display = 'block';
            resultEl.innerHTML = `
                <div class="estimate-row"><span class="estimate-label">Pairs</span><span class="estimate-value">${est.n_pairs}</span></div>
                <div class="estimate-row"><span class="estimate-label">Total time</span><span class="estimate-value">${est.total_s}s</span></div>
                <div class="estimate-row"><span class="estimate-label">Pair time</span><span class="estimate-value">${est.pairs_s}s</span></div>
                <div class="estimate-row"><span class="estimate-label">Wave time</span><span class="estimate-value">${est.wave_s}s</span></div>
                <div class="estimate-row"><span class="estimate-label">IR length</span><span class="estimate-value">${est.ir_length_s}s</span></div>
                ${est.transition_hz ? `<div class="estimate-row"><span class="estimate-label">Transition</span><span class="estimate-value">${est.transition_hz} Hz</span></div>` : ''}
                ${est.memory ? `<div class="estimate-row"><span class="estimate-label">Memory</span><span class="estimate-value">${est.memory.host_gb ? est.memory.host_gb.toFixed(1) + ' GB' : 'N/A'}</span></div>` : ''}
            `;
            this.setStatus('Estimate complete');
        } catch (e) {
            alert('Estimate failed: ' + e.message);
            this.setStatus('Estimate failed: ' + e.message);
        }
    }

    async runSimulation() {
        const progressEl = document.getElementById('run-progress');
        const fillEl = document.getElementById('progress-fill');
        const msgEl = document.getElementById('progress-message');
        const runBtn = document.getElementById('btn-run');

        try {
            runBtn.disabled = true;
            this.setStatus('Preparing simulation...');
            await API.prepareSimulation(this.getSimulationParams());

            this.setStatus('Starting simulation...');
            await API.runSimulation(1);

            progressEl.style.display = 'block';
            fillEl.style.width = '0%';
            msgEl.textContent = 'Starting...';

            // Poll for status
            this.statusPollInterval = setInterval(async () => {
                try {
                    const status = await API.getSimulationStatus();
                    fillEl.style.width = (status.progress * 100).toFixed(0) + '%';
                    msgEl.textContent = status.message;

                    if (status.status === 'done') {
                        clearInterval(this.statusPollInterval);
                        this.statusPollInterval = null;
                        progressEl.style.display = 'none';
                        runBtn.disabled = false;
                        this.setStatus('Simulation complete');
                        await this.loadResults();
                        this.switchTab('tab-results');
                    } else if (status.status === 'error') {
                        clearInterval(this.statusPollInterval);
                        this.statusPollInterval = null;
                        progressEl.style.display = 'none';
                        runBtn.disabled = false;
                        this.setStatus('Simulation failed: ' + status.error);
                        alert('Simulation failed: ' + status.error);
                    }
                } catch (e) {
                    console.error('Status poll error:', e);
                }
            }, 500);
        } catch (e) {
            runBtn.disabled = false;
            progressEl.style.display = 'none';
            alert('Failed to start simulation: ' + e.message);
            this.setStatus('Error: ' + e.message);
        }
    }

    // ---- Results ----

    async loadResults() {
        try {
            this.results = await API.getResults();
            this.updateResultsPanel();
        } catch (e) {
            this.setStatus('Failed to load results: ' + e.message);
        }
    }

    updateResultsPanel() {
        const el = document.getElementById('results-content');
        if (!this.results || !this.results.pairs.length) {
            el.innerHTML = '<p class="placeholder">No results available</p>';
            return;
        }

        const meta = this.results.meta || {};
        let html = `
            <div class="panel">
                <div class="panel-header"><h3>Simulation Info</h3></div>
                <div class="panel-content">
                    <div class="room-stat"><span class="room-stat-label">Mode</span><span class="room-stat-value">${meta.mode || 'N/A'}</span></div>
                    <div class="room-stat"><span class="room-stat-label">Sample rate</span><span class="room-stat-value">${this.results.fs || 'N/A'} Hz</span></div>
                    <div class="room-stat"><span class="room-stat-label">Duration</span><span class="room-stat-value">${meta.duration_s || 'N/A'}s</span></div>
                    <div class="room-stat"><span class="room-stat-label">Engine</span><span class="room-stat-value">${meta.engine_used || 'N/A'}</span></div>
                    ${meta.transition_hz ? `<div class="room-stat"><span class="room-stat-label">Transition</span><span class="room-stat-value">${meta.transition_hz} Hz</span></div>` : ''}
                </div>
            </div>
        `;

        for (const pair of this.results.pairs) {
            const p = pair.parameters || {};
            const t30 = this.formatBandValue(p.T30, 's');
            const edt = this.formatBandValue(p.EDT, 's');
            const c80 = this.formatBandValue(p.C80, 'dB');
            const d50 = this.formatBandValue(p.D50, '');
            const sti = p.STI !== undefined ? p.STI.toFixed(2) : 'N/A';

            html += `
                <div class="result-pair">
                    <div class="result-pair-header">
                        <span class="result-pair-title">${pair.source}<span class="arrow">&rarr;</span>${pair.receiver}</span>
                    </div>
                    <div class="result-params">
                        <div class="result-param">
                            <div class="result-param-label">T30 (500-1k)</div>
                            <div class="result-param-value">${t30}<span class="result-param-unit"> s</span></div>
                        </div>
                        <div class="result-param">
                            <div class="result-param-label">EDT (500-1k)</div>
                            <div class="result-param-value">${edt}<span class="result-param-unit"> s</span></div>
                        </div>
                        <div class="result-param">
                            <div class="result-param-label">C80 (500-1k)</div>
                            <div class="result-param-value">${c80}<span class="result-param-unit"> dB</span></div>
                        </div>
                        <div class="result-param">
                            <div class="result-param-label">D50 (500-1k)</div>
                            <div class="result-param-value">${d50}</div>
                        </div>
                        <div class="result-param">
                            <div class="result-param-label">STI</div>
                            <div class="result-param-value">${sti}</div>
                        </div>
                        <div class="result-param">
                            <div class="result-param-label">Duration</div>
                            <div class="result-param-value">${pair.duration.toFixed(2)}<span class="result-param-unit"> s</span></div>
                        </div>
                    </div>
                    <div class="result-actions">
                        <button class="btn-secondary" onclick="app.showIRChart('${pair.source}', '${pair.receiver}')">IR</button>
                        <button class="btn-secondary" onclick="app.showDecayChart('${pair.source}', '${pair.receiver}')">Decay</button>
                        <button class="btn-secondary" onclick="app.playWav('${pair.source}', '${pair.receiver}', 'binaural')">Play</button>
                        <button class="btn-secondary" onclick="app.downloadWav('${pair.source}', '${pair.receiver}', 'binaural')">Download</button>
                    </div>
                    <div id="chart-${pair.source}-${pair.receiver}" class="chart-container" style="display:none;">
                        <canvas id="canvas-${pair.source}-${pair.receiver}"></canvas>
                    </div>
                </div>
            `;
        }
        el.innerHTML = html;
    }

    formatBandValue(val, unit) {
        if (val === undefined || val === null) return 'N/A';
        if (Array.isArray(val)) {
            // Average of 500Hz and 1kHz bands (indices 2 and 3)
            const mid = [val[2], val[3]].filter(v => v !== null && v !== undefined);
            if (mid.length === 0) return 'N/A';
            const avg = mid.reduce((a, b) => a + b, 0) / mid.length;
            return avg.toFixed(2);
        }
        return typeof val === 'number' ? val.toFixed(2) : val;
    }

    async showIRChart(source, receiver) {
        const containerId = `chart-${source}-${receiver}`;
        const canvasId = `canvas-${source}-${receiver}`;
        const container = document.getElementById(containerId);
        if (container.style.display === 'none') {
            container.style.display = 'block';
            try {
                const data = await API.getPairIR(source, receiver, 'omni');
                this.renderLineChart(canvasId, 'Impulse Response', data.t, data.amplitude, 'Time (s)', 'Amplitude');
            } catch (e) {
                console.error('Failed to load IR:', e);
            }
        } else {
            container.style.display = 'none';
        }
    }

    async showDecayChart(source, receiver) {
        const containerId = `chart-${source}-${receiver}`;
        const canvasId = `canvas-${source}-${receiver}`;
        const container = document.getElementById(containerId);
        if (container.style.display === 'none') {
            container.style.display = 'block';
            try {
                const data = await API.getPairDecay(source, receiver);
                this.renderDecayChart(canvasId, data.curves);
            } catch (e) {
                console.error('Failed to load decay:', e);
            }
        } else {
            container.style.display = 'none';
        }
    }

    renderLineChart(canvasId, title, xData, yData, xLabel, yLabel) {
        const ctx = document.getElementById(canvasId).getContext('2d');
        if (this.charts[canvasId]) {
            this.charts[canvasId].destroy();
        }
        this.charts[canvasId] = new Chart(ctx, {
            type: 'line',
            data: {
                labels: xData.map(x => x.toFixed(3)),
                datasets: [{
                    label: title,
                    data: yData,
                    borderColor: '#4a9eff',
                    backgroundColor: 'rgba(74, 158, 255, 0.1)',
                    borderWidth: 1,
                    pointRadius: 0,
                    fill: true,
                }],
            },
            options: {
                responsive: true,
                maintainAspectRatio: false,
                plugins: {
                    legend: { display: false },
                    title: { display: true, text: title, color: '#e8e8e8' },
                },
                scales: {
                    x: {
                        title: { display: true, text: xLabel, color: '#a0a0b0' },
                        ticks: { color: '#a0a0b0', maxTicksLimit: 10 },
                        grid: { color: '#2a3a5a' },
                    },
                    y: {
                        title: { display: true, text: yLabel, color: '#a0a0b0' },
                        ticks: { color: '#a0a0b0' },
                        grid: { color: '#2a3a5a' },
                    },
                },
            },
        });
    }

    renderDecayChart(canvasId, curves) {
        const ctx = document.getElementById(canvasId).getContext('2d');
        if (this.charts[canvasId]) {
            this.charts[canvasId].destroy();
        }
        const colors = ['#e94560', '#ff9800', '#ffeb3b', '#4caf50', '#4a9eff', '#9c27b0', '#e91e63'];
        const datasets = Object.entries(curves).map(([band, data], i) => ({
            label: band + ' Hz',
            data: data.db.map((y, j) => ({ x: data.t[j], y })),
            borderColor: colors[i % colors.length],
            borderWidth: 1.5,
            pointRadius: 0,
            fill: false,
        }));
        this.charts[canvasId] = new Chart(ctx, {
            type: 'line',
            data: { datasets },
            options: {
                responsive: true,
                maintainAspectRatio: false,
                plugins: {
                    legend: {
                        display: true,
                        labels: { color: '#a0a0b0', font: { size: 10 } },
                    },
                    title: { display: true, text: 'Schroeder Decay Curves', color: '#e8e8e8' },
                },
                scales: {
                    x: {
                        type: 'linear',
                        title: { display: true, text: 'Time (s)', color: '#a0a0b0' },
                        ticks: { color: '#a0a0b0' },
                        grid: { color: '#2a3a5a' },
                    },
                    y: {
                        title: { display: true, text: 'Level (dB)', color: '#a0a0b0' },
                        ticks: { color: '#a0a0b0' },
                        grid: { color: '#2a3a5a' },
                        min: -80,
                        max: 5,
                    },
                },
            },
        });
    }

    playWav(source, receiver, which) {
        const url = API.getPairWavUrl(source, receiver, which);
        const audio = new Audio(url);
        audio.play().catch(e => alert('Playback failed: ' + e.message));
        this.setStatus(`Playing ${source} -> ${receiver} (${which})`);
    }

    downloadWav(source, receiver, which) {
        const url = API.getPairWavUrl(source, receiver, which);
        const a = document.createElement('a');
        a.href = url;
        a.download = `${source}__${receiver}_${which}.wav`;
        a.click();
        this.setStatus(`Downloading ${source} -> ${receiver} (${which})`);
    }

    // ---- Settings ----

    saveSettings() {
        const url = document.getElementById('setting-server-url').value;
        localStorage.setItem('auralis_server_url', url);
        API.baseUrl = url;
        this.closeModal('modal-settings');
        this.connectToBackend();
        this.setStatus('Settings saved');
    }
}

// Initialize the app when the DOM is ready
let app;
document.addEventListener('DOMContentLoaded', () => {
    app = new AuralisApp();
});
