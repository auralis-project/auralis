// Auralis Studio - API Client

const API = {
    baseUrl: localStorage.getItem('auralis_server_url') || 'http://localhost:8000',

    async request(method, path, body = null, isForm = false) {
        const url = this.baseUrl + path;
        const options = {
            method,
            headers: {},
        };
        if (body !== null) {
            if (isForm) {
                options.body = body;
            } else {
                options.headers['Content-Type'] = 'application/json';
                options.body = JSON.stringify(body);
            }
        }
        const response = await fetch(url, options);
        if (!response.ok) {
            let detail = response.statusText;
            try {
                const err = await response.json();
                detail = err.detail || detail;
            } catch (e) {}
            throw new Error(detail);
        }
        const contentType = response.headers.get('content-type') || '';
        if (contentType.includes('application/json')) {
            return response.json();
        }
        return response;
    },

    get(path) { return this.request('GET', path); },
    post(path, body) { return this.request('POST', path, body); },
    put(path, body) { return this.request('PUT', path, body); },
    delete(path) { return this.request('DELETE', path); },
    postForm(path, formData) { return this.request('POST', path, formData, true); },

    // Info
    async getInfo() { return this.get('/api/info'); },
    async getMaterials(query = '') { return this.get('/api/materials?query=' + encodeURIComponent(query)); },
    async getMaterial(id) { return this.get('/api/materials/' + encodeURIComponent(id)); },

    // Room
    async createShoebox(data) { return this.post('/api/room/shoebox', data); },
    async importRoom(file, materialsJson) {
        const fd = new FormData();
        fd.append('file', file);
        fd.append('materials_json', materialsJson);
        return this.postForm('/api/room/import', fd);
    },
    async getRoom() { return this.get('/api/room'); },
    async setLayerMaterial(layer, material) { return this.put('/api/room/material', { layer, material }); },
    async deleteRoom() { return this.delete('/api/room'); },
    async getReverbEstimate() { return this.get('/api/room/reverb-estimate'); },

    // Sources
    async createSource(data) { return this.post('/api/sources', data); },
    async listSources() { return this.get('/api/sources'); },
    async updateSource(name, data) { return this.put('/api/sources/' + encodeURIComponent(name), data); },
    async deleteSource(name) { return this.delete('/api/sources/' + encodeURIComponent(name)); },

    // Receivers
    async createReceiver(data) { return this.post('/api/receivers', data); },
    async listReceivers() { return this.get('/api/receivers'); },
    async updateReceiver(name, data) { return this.put('/api/receivers/' + encodeURIComponent(name), data); },
    async deleteReceiver(name) { return this.delete('/api/receivers/' + encodeURIComponent(name)); },

    // Simulation
    async prepareSimulation(data) { return this.post('/api/simulation/prepare', data); },
    async estimateSimulation() { return this.get('/api/simulation/estimate'); },
    async runSimulation(pairWorkers = 1) { return this.post('/api/simulation/run', { pair_workers: pairWorkers }); },
    async getSimulationStatus() { return this.get('/api/simulation/status'); },

    // Results
    async getResults() { return this.get('/api/results'); },
    async getPairResult(source, receiver) {
        return this.get('/api/results/' + encodeURIComponent(source) + '/' + encodeURIComponent(receiver));
    },
    async getPairIR(source, receiver, which = 'omni') {
        return this.get('/api/results/' + encodeURIComponent(source) + '/' + encodeURIComponent(receiver) + '/ir?which=' + which);
    },
    async getPairDecay(source, receiver) {
        return this.get('/api/results/' + encodeURIComponent(source) + '/' + encodeURIComponent(receiver) + '/decay');
    },
    getPairWavUrl(source, receiver, which = 'binaural') {
        return this.baseUrl + '/api/results/' + encodeURIComponent(source) + '/' + encodeURIComponent(receiver) + '/wav/' + which;
    },
};
