// Auralis Studio - 3D Scene Visualization with Three.js

class Scene3D {
    constructor(containerId) {
        this.container = document.getElementById(containerId);
        this.scene = null;
        this.camera = null;
        this.renderer = null;
        this.controls = null;
        this.roomMesh = null;
        this.gridHelper = null;
        this.axesHelper = null;
        this.sourceMarkers = new Map();
        this.receiverMarkers = new Map();
        this.selectedObject = null;
        this.raycaster = new THREE.Raycaster();
        this.mouse = new THREE.Vector2();
        this.onSelect = null;
        this.onCoordChange = null;
        this.roomData = null;
        this.animationId = null;

        this.init();
    }

    init() {
        const width = this.container.clientWidth;
        const height = this.container.clientHeight;

        // Scene
        this.scene = new THREE.Scene();
        this.scene.background = new THREE.Color(0x1a1a2e);
        this.scene.fog = new THREE.Fog(0x1a1a2e, 30, 100);

        // Camera
        this.camera = new THREE.PerspectiveCamera(50, width / height, 0.1, 1000);
        this.camera.position.set(10, 8, 10);
        this.camera.lookAt(0, 0, 0);

        // Renderer
        this.renderer = new THREE.WebGLRenderer({ antialias: true });
        this.renderer.setSize(width, height);
        this.renderer.setPixelRatio(window.devicePixelRatio);
        this.renderer.shadowMap.enabled = true;
        this.renderer.shadowMap.type = THREE.PCFSoftShadowMap;
        this.container.appendChild(this.renderer.domElement);

        // Controls
        this.controls = new THREE.OrbitControls(this.camera, this.renderer.domElement);
        this.controls.enableDamping = true;
        this.controls.dampingFactor = 0.05;
        this.controls.maxPolarAngle = Math.PI / 2 + 0.1;
        this.controls.minDistance = 1;
        this.controls.maxDistance = 200;

        // Lights
        const ambientLight = new THREE.AmbientLight(0xffffff, 0.5);
        this.scene.add(ambientLight);

        const dirLight = new THREE.DirectionalLight(0xffffff, 0.8);
        dirLight.position.set(10, 20, 10);
        dirLight.castShadow = true;
        dirLight.shadow.mapSize.width = 2048;
        dirLight.shadow.mapSize.height = 2048;
        this.scene.add(dirLight);

        const fillLight = new THREE.DirectionalLight(0x4a9eff, 0.3);
        fillLight.position.set(-10, 10, -10);
        this.scene.add(fillLight);

        // Grid and axes
        this.gridHelper = new THREE.GridHelper(50, 50, 0x2a3a5a, 0x1e2a4a);
        this.gridHelper.position.y = 0;
        this.scene.add(this.gridHelper);

        this.axesHelper = new THREE.AxesHelper(3);
        this.scene.add(this.axesHelper);

        // Event listeners
        this.renderer.domElement.addEventListener('click', (e) => this.onClick(e));
        this.renderer.domElement.addEventListener('mousemove', (e) => this.onMouseMove(e));
        window.addEventListener('resize', () => this.onResize());

        // Start animation loop
        this.animate();
    }

    animate() {
        this.animationId = requestAnimationFrame(() => this.animate());
        this.controls.update();
        this.renderer.render(this.scene, this.camera);
    }

    onResize() {
        const width = this.container.clientWidth;
        const height = this.container.clientHeight;
        this.camera.aspect = width / height;
        this.camera.updateProjectionMatrix();
        this.renderer.setSize(width, height);
    }

    onClick(event) {
        const rect = this.renderer.domElement.getBoundingClientRect();
        this.mouse.x = ((event.clientX - rect.left) / rect.width) * 2 - 1;
        this.mouse.y = -((event.clientY - rect.top) / rect.height) * 2 + 1;

        this.raycaster.setFromCamera(this.mouse, this.camera);
        const objects = [];
        this.sourceMarkers.forEach((marker) => objects.push(marker.group));
        this.receiverMarkers.forEach((marker) => objects.push(marker.group));

        const intersects = this.raycaster.intersectObjects(objects, true);
        if (intersects.length > 0) {
            let obj = intersects[0].object;
            while (obj.parent && !obj.userData.selectable) {
                obj = obj.parent;
            }
            if (obj.userData.selectable && this.onSelect) {
                this.onSelect(obj.userData.type, obj.userData.name);
            }
        } else if (this.onSelect) {
            this.onSelect(null, null);
        }
    }

    onMouseMove(event) {
        if (!this.onCoordChange || !this.roomData) return;
        const rect = this.renderer.domElement.getBoundingClientRect();
        this.mouse.x = ((event.clientX - rect.left) / rect.width) * 2 - 1;
        this.mouse.y = -((event.clientY - rect.top) / rect.height) * 2 + 1;

        this.raycaster.setFromCamera(this.mouse, this.camera);
        const plane = new THREE.Plane(new THREE.Vector3(0, 1, 0), 0);
        const point = new THREE.Vector3();
        if (this.raycaster.ray.intersectPlane(plane, point)) {
            this.onCoordChange(point.x, point.z, 0);
        }
    }

    // ---- Room ----

    setRoom(roomData) {
        this.roomData = roomData;
        this.clearRoom();
        if (!roomData || !roomData.vertices || !roomData.faces) return;

        const vertices = roomData.vertices;
        const faces = roomData.faces;
        const faceLayer = roomData.face_layer;
        const layerNames = roomData.layer_names;
        const materials = roomData.materials || {};

        // Build geometry with per-layer groups for coloring
        const positions = [];
        const colors = [];
        const layerColors = this.generateLayerColors(layerNames.length);

        for (let i = 0; i < faces.length; i++) {
            const face = faces[i];
            const layerIdx = faceLayer[i];
            const color = layerColors[layerIdx % layerColors.length];
            for (let j = 0; j < 3; j++) {
                const v = vertices[face[j]];
                // Three.js uses Y-up, Auralis uses Z-up. Swap Y and Z.
                positions.push(v[0], v[2], v[1]);
                colors.push(color.r, color.g, color.b);
            }
        }

        const geometry = new THREE.BufferGeometry();
        geometry.setAttribute('position', new THREE.Float32BufferAttribute(positions, 3));
        geometry.setAttribute('color', new THREE.Float32BufferAttribute(colors, 3));
        geometry.computeVertexNormals();

        const material = new THREE.MeshStandardMaterial({
            vertexColors: true,
            side: THREE.DoubleSide,
            transparent: true,
            opacity: 0.85,
            roughness: 0.8,
            metalness: 0.1,
        });

        this.roomMesh = new THREE.Mesh(geometry, material);
        this.roomMesh.castShadow = true;
        this.roomMesh.receiveShadow = true;
        this.scene.add(this.roomMesh);

        // Add wireframe overlay
        const wireframeGeo = new THREE.WireframeGeometry(geometry);
        const wireframeMat = new THREE.LineBasicMaterial({
            color: 0x4a9eff,
            transparent: true,
            opacity: 0.15,
        });
        const wireframe = new THREE.LineSegments(wireframeGeo, wireframeMat);
        this.roomMesh.add(wireframe);

        // Adjust camera and grid to fit room
        this.fitToRoom(roomData);
    }

    generateLayerColors(count) {
        const colors = [];
        const hueStep = 1.0 / Math.max(count, 1);
        for (let i = 0; i < count; i++) {
            const c = new THREE.Color();
            c.setHSL((i * hueStep + 0.55) % 1.0, 0.5, 0.55);
            colors.push(c);
        }
        return colors;
    }

    clearRoom() {
        if (this.roomMesh) {
            this.scene.remove(this.roomMesh);
            this.roomMesh.geometry.dispose();
            this.roomMesh.material.dispose();
            this.roomMesh = null;
        }
    }

    fitToRoom(roomData) {
        if (!roomData.bbox) return;
        const min = roomData.bbox.min;
        const max = roomData.bbox.max;
        // Auralis Z-up -> Three.js Y-up
        const center = new THREE.Vector3(
            (min[0] + max[0]) / 2,
            (min[2] + max[2]) / 2,
            (min[1] + max[1]) / 2
        );
        const size = new THREE.Vector3(
            max[0] - min[0],
            max[2] - min[2],
            max[1] - min[1]
        );
        const maxDim = Math.max(size.x, size.y, size.z);
        const dist = maxDim * 1.8;

        this.controls.target.copy(center);
        this.camera.position.set(
            center.x + dist * 0.7,
            center.y + dist * 0.6,
            center.z + dist * 0.7
        );
        this.camera.lookAt(center);
        this.controls.update();

        // Resize grid
        if (this.gridHelper) {
            this.scene.remove(this.gridHelper);
        }
        const gridSize = Math.ceil(maxDim * 3);
        this.gridHelper = new THREE.GridHelper(gridSize, gridSize, 0x2a3a5a, 0x1e2a4a);
        this.gridHelper.position.y = min[2];
        this.scene.add(this.gridHelper);
    }

    // ---- Sources ----

    addSource(name, position, directivity) {
        this.removeSource(name);
        const group = new THREE.Group();
        // Auralis Z-up -> Three.js Y-up: (x, y, z) -> (x, z, y)
        group.position.set(position[0], position[2], position[1]);
        group.userData = { selectable: true, type: 'source', name };

        // Source sphere
        const sphereGeo = new THREE.SphereGeometry(0.15, 24, 24);
        const sphereMat = new THREE.MeshStandardMaterial({
            color: 0xe94560,
            emissive: 0xe94560,
            emissiveIntensity: 0.3,
            roughness: 0.3,
        });
        const sphere = new THREE.Mesh(sphereGeo, sphereMat);
        sphere.castShadow = true;
        group.add(sphere);

        // Direction cone (shows where the source points)
        const coneGeo = new THREE.ConeGeometry(0.08, 0.4, 16);
        const coneMat = new THREE.MeshStandardMaterial({
            color: 0xff6b88,
            emissive: 0xff6b88,
            emissiveIntensity: 0.2,
        });
        const cone = new THREE.Mesh(coneGeo, coneMat);
        cone.position.set(0.3, 0, 0);
        cone.rotation.z = -Math.PI / 2;
        group.add(cone);

        // Pulse ring
        const ringGeo = new THREE.RingGeometry(0.2, 0.25, 32);
        const ringMat = new THREE.MeshBasicMaterial({
            color: 0xe94560,
            side: THREE.DoubleSide,
            transparent: true,
            opacity: 0.5,
        });
        const ring = new THREE.Mesh(ringGeo, ringMat);
        ring.rotation.x = -Math.PI / 2;
        group.add(ring);

        // Label
        const label = this.makeLabel(name, '#e94560');
        label.position.set(0, 0.4, 0);
        group.add(label);

        this.scene.add(group);
        this.sourceMarkers.set(name, { group, sphere, cone, ring, label });
    }

    removeSource(name) {
        const marker = this.sourceMarkers.get(name);
        if (marker) {
            this.scene.remove(marker.group);
            this.disposeGroup(marker.group);
            this.sourceMarkers.delete(name);
        }
    }

    updateSourcePosition(name, position) {
        const marker = this.sourceMarkers.get(name);
        if (marker) {
            marker.group.position.set(position[0], position[2], position[1]);
        }
    }

    updateSourceOrientation(name, forward) {
        const marker = this.sourceMarkers.get(name);
        if (marker && forward) {
            // Auralis Z-up -> Three.js Y-up
            const fwd = new THREE.Vector3(forward[0], forward[2], forward[1]).normalize();
            const quaternion = new THREE.Quaternion();
            quaternion.setFromUnitVectors(new THREE.Vector3(1, 0, 0), fwd);
            marker.group.quaternion.copy(quaternion);
        }
    }

    clearSources() {
        this.sourceMarkers.forEach((marker, name) => this.removeSource(name));
    }

    // ---- Receivers ----

    addReceiver(name, position, forward) {
        this.removeReceiver(name);
        const group = new THREE.Group();
        group.position.set(position[0], position[2], position[1]);
        group.userData = { selectable: true, type: 'receiver', name };

        // Receiver: head-like shape (sphere + direction indicator)
        const sphereGeo = new THREE.SphereGeometry(0.12, 24, 24);
        const sphereMat = new THREE.MeshStandardMaterial({
            color: 0x4a9eff,
            emissive: 0x4a9eff,
            emissiveIntensity: 0.3,
            roughness: 0.3,
        });
        const sphere = new THREE.Mesh(sphereGeo, sphereMat);
        sphere.castShadow = true;
        group.add(sphere);

        // Direction arrow (where the listener faces)
        const arrowGeo = new THREE.ConeGeometry(0.06, 0.3, 16);
        const arrowMat = new THREE.MeshStandardMaterial({
            color: 0x6bb6ff,
            emissive: 0x6bb6ff,
            emissiveIntensity: 0.2,
        });
        const arrow = new THREE.Mesh(arrowGeo, arrowMat);
        arrow.position.set(0.25, 0, 0);
        arrow.rotation.z = -Math.PI / 2;
        group.add(arrow);

        // Ear indicators (two small spheres on sides)
        const earGeo = new THREE.SphereGeometry(0.04, 12, 12);
        const earMat = new THREE.MeshStandardMaterial({ color: 0x2a7acc });
        const earL = new THREE.Mesh(earGeo, earMat);
        earL.position.set(0, 0, 0.12);
        group.add(earL);
        const earR = new THREE.Mesh(earGeo, earMat);
        earR.position.set(0, 0, -0.12);
        group.add(earR);

        // Label
        const label = this.makeLabel(name, '#4a9eff');
        label.position.set(0, 0.35, 0);
        group.add(label);

        // Set initial orientation
        if (forward) {
            const fwd = new THREE.Vector3(forward[0], forward[2], forward[1]).normalize();
            const quaternion = new THREE.Quaternion();
            quaternion.setFromUnitVectors(new THREE.Vector3(1, 0, 0), fwd);
            group.quaternion.copy(quaternion);
        }

        this.scene.add(group);
        this.receiverMarkers.set(name, { group, sphere, arrow, label });
    }

    removeReceiver(name) {
        const marker = this.receiverMarkers.get(name);
        if (marker) {
            this.scene.remove(marker.group);
            this.disposeGroup(marker.group);
            this.receiverMarkers.delete(name);
        }
    }

    updateReceiverPosition(name, position) {
        const marker = this.receiverMarkers.get(name);
        if (marker) {
            marker.group.position.set(position[0], position[2], position[1]);
        }
    }

    updateReceiverOrientation(name, forward) {
        const marker = this.receiverMarkers.get(name);
        if (marker && forward) {
            const fwd = new THREE.Vector3(forward[0], forward[2], forward[1]).normalize();
            const quaternion = new THREE.Quaternion();
            quaternion.setFromUnitVectors(new THREE.Vector3(1, 0, 0), fwd);
            marker.group.quaternion.copy(quaternion);
        }
    }

    clearReceivers() {
        this.receiverMarkers.forEach((marker, name) => this.removeReceiver(name));
    }

    // ---- Helpers ----

    makeLabel(text, color) {
        const canvas = document.createElement('canvas');
        const ctx = canvas.getContext('2d');
        canvas.width = 256;
        canvas.height = 64;
        ctx.fillStyle = 'rgba(0, 0, 0, 0.6)';
        if (ctx.roundRect) {
            ctx.roundRect(0, 0, 256, 64, 12);
        } else {
            ctx.rect(0, 0, 256, 64);
        }
        ctx.fill();
        ctx.font = 'bold 28px Segoe UI, sans-serif';
        ctx.fillStyle = color;
        ctx.textAlign = 'center';
        ctx.textBaseline = 'middle';
        ctx.fillText(text, 128, 32);
        const texture = new THREE.CanvasTexture(canvas);
        const spriteMat = new THREE.SpriteMaterial({ map: texture, transparent: true });
        const sprite = new THREE.Sprite(spriteMat);
        sprite.scale.set(0.8, 0.2, 1);
        return sprite;
    }

    disposeGroup(group) {
        group.traverse((child) => {
            if (child.geometry) child.geometry.dispose();
            if (child.material) {
                if (child.material.map) child.material.map.dispose();
                child.material.dispose();
            }
        });
    }

    // ---- View controls ----

    setView(view) {
        if (!this.roomData || !this.roomData.bbox) return;
        const min = this.roomData.bbox.min;
        const max = this.roomData.bbox.max;
        const center = new THREE.Vector3(
            (min[0] + max[0]) / 2,
            (min[2] + max[2]) / 2,
            (min[1] + max[1]) / 2
        );
        const size = Math.max(
            max[0] - min[0],
            max[2] - min[2],
            max[1] - min[1]
        );
        const dist = size * 2;

        switch (view) {
            case 'top':
                this.camera.position.set(center.x, center.y + dist, center.z + 0.01);
                break;
            case 'front':
                this.camera.position.set(center.x, center.y, center.z + dist);
                break;
            case 'side':
                this.camera.position.set(center.x + dist, center.y, center.z);
                break;
            case 'perspective':
            default:
                this.camera.position.set(
                    center.x + dist * 0.7,
                    center.y + dist * 0.6,
                    center.z + dist * 0.7
                );
                break;
        }
        this.controls.target.copy(center);
        this.camera.lookAt(center);
        this.controls.update();
    }

    toggleGrid(visible) {
        if (this.gridHelper) this.gridHelper.visible = visible;
    }

    toggleAxes(visible) {
        if (this.axesHelper) this.axesHelper.visible = visible;
    }

    resetCamera() {
        this.setView('perspective');
    }

    selectObject(type, name) {
        // Deselect all
        this.sourceMarkers.forEach((marker) => {
            marker.sphere.material.emissiveIntensity = 0.3;
        });
        this.receiverMarkers.forEach((marker) => {
            marker.sphere.material.emissiveIntensity = 0.3;
        });

        // Select the requested one
        if (type === 'source' && this.sourceMarkers.has(name)) {
            const marker = this.sourceMarkers.get(name);
            marker.sphere.material.emissiveIntensity = 0.8;
        } else if (type === 'receiver' && this.receiverMarkers.has(name)) {
            const marker = this.receiverMarkers.get(name);
            marker.sphere.material.emissiveIntensity = 0.8;
        }
        this.selectedObject = { type, name };
    }

    destroy() {
        if (this.animationId) {
            cancelAnimationFrame(this.animationId);
        }
        this.clearRoom();
        this.clearSources();
        this.clearReceivers();
        if (this.renderer) {
            this.renderer.dispose();
            this.renderer.domElement.remove();
        }
    }
}
