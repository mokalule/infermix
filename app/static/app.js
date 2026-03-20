// Global variables
let socket = null;
let currentResults = null;
let currentMixtureData = [];
let analysisInProgress = false;
let darkMode = false;
let connectionRetries = 0;
const MAX_RETRIES = 5;
let connectionMonitor = null;
let isConnected = false;
let fileSummaries = {
    mixture: null,
    suspect: null,
    frequency: null
};

// Initialize when page loads
document.addEventListener('DOMContentLoaded', function() {
    initializeSocket();
    setupEventListeners();
    setupFileUploads();
    loadSessionState();
    initializeTheme();
    initializeAnimations();
    startConnectionMonitor();
});

function initializeSocket() {
    try {
        // Close existing socket if any
        if (socket) {
            socket.close();
            socket = null;
        }
        
        socket = io({
            reconnection: true,
            reconnectionAttempts: MAX_RETRIES,
            reconnectionDelay: 1000,
            reconnectionDelayMax: 5000,
            timeout: 20000
        });
        
        socket.on('connect', function() {
            console.log('Connected to server');
            isConnected = true;
            connectionRetries = 0;
            updateConnectionStatus(true);
            showNotification('Connected to analysis server', 'success');
            
            // Update UI elements based on connection
            const analyzeBtn = document.getElementById('analyzeBtn');
            if (analyzeBtn) {
                analyzeBtn.disabled = false;
                analyzeBtn.title = 'Run analysis';
            }
        });
        
        socket.on('disconnect', function(reason) {
            console.log('Disconnected from server:', reason);
            isConnected = false;
            updateConnectionStatus(false, reason);
            
            if (reason === 'io server disconnect') {
                // Server initiated disconnect
                showDisconnectedNotification('Server disconnected', 'The server has closed the connection. Please refresh the page.', 'danger');
            } else {
                // Client lost connection
                showDisconnectedNotification('Connection lost', 'Attempting to reconnect...', 'warning');
            }
            
            // Disable analysis button
            const analyzeBtn = document.getElementById('analyzeBtn');
            if (analyzeBtn) {
                analyzeBtn.disabled = true;
                analyzeBtn.title = 'Connection lost - cannot run analysis';
            }
        });
        
        socket.on('reconnect', function(attemptNumber) {
            console.log('Reconnected to server after', attemptNumber, 'attempts');
            isConnected = true;
            connectionRetries = 0;
            updateConnectionStatus(true);
            showNotification('Reconnected to server', 'success');
            
            // Re-enable analysis button
            const analyzeBtn = document.getElementById('analyzeBtn');
            if (analyzeBtn) {
                analyzeBtn.disabled = false;
                analyzeBtn.title = 'Run analysis';
            }
        });
        
        socket.on('reconnect_attempt', function(attemptNumber) {
            console.log('Reconnection attempt:', attemptNumber);
            connectionRetries = attemptNumber;
            updateReconnectionStatus(attemptNumber);
        });
        
        socket.on('reconnect_error', function(error) {
            console.error('Reconnection error:', error);
            updateReconnectionError(error);
        });
        
        socket.on('reconnect_failed', function() {
            console.error('Reconnection failed after', MAX_RETRIES, 'attempts');
            showDisconnectedNotification(
                'Connection failed', 
                'Unable to reconnect to server. Please check your internet connection and refresh the page.', 
                'danger'
            );
        });
        
        socket.on('progress', function(data) {
            updateProgress(data.progress, data.message);
        });
        
        socket.on('connected', function(data) {
            console.log('Server connection confirmed:', data);
        });
        
        socket.on('error', function(error) {
            console.error('Socket error:', error);
            showNotification('Connection error: ' + error, 'danger');
        });
        
    } catch (error) {
        console.error('Failed to initialize socket:', error);
        showDisconnectedNotification(
            'Connection failed', 
            'Unable to connect to analysis server. Please check if the server is running.', 
            'danger'
        );
    }
}

function toggleEnhancedPgParams() {
    const checkbox = document.getElementById('run_pg_enhanced');
    const paramsDiv = document.getElementById('enhancedPgParams');

    if (!checkbox || !paramsDiv) return;

    if (checkbox.checked) {
        paramsDiv.style.display = 'block';
        paramsDiv.classList.add('bounce-in');
    } else {
        paramsDiv.style.display = 'none';
    }
}

function toggleEnhancedPgParams() {
    const checkbox = document.getElementById('run_pg_enhanced');
    const paramsDiv = document.getElementById('enhancedPgParams');

    if (!checkbox || !paramsDiv) return;

    if (checkbox.checked) {
        paramsDiv.style.display = 'block';
    } else {
        paramsDiv.style.display = 'none';
    }
}

function formatScientific(value) {
    if (value === null || value === undefined || isNaN(value)) {
        return 'N/A';
    }

    const num = Number(value);

    if (num === 0) return '0';

    // If very large or very small, use scientific notation
    if (Math.abs(num) >= 1e4 || Math.abs(num) < 1e-3) {
        return num.toExponential(2);
    }

    return num.toFixed(4);
}

function updateConnectionStatus(connected, reason = '') {
    const navbar = document.querySelector('.navbar');
    const connectionIndicator = document.getElementById('connectionIndicator') || createConnectionIndicator();
    
    if (connected) {
        connectionIndicator.className = 'connection-indicator connected';
        connectionIndicator.innerHTML = '<i class="fas fa-wifi me-1"></i>Connected';
        navbar.classList.remove('connection-lost');
        navbar.classList.add('connection-active');
        
        // Remove any existing connection warnings
        const existingWarnings = document.querySelectorAll('.connection-warning');
        existingWarnings.forEach(warning => warning.remove());
    } else {
        connectionIndicator.className = 'connection-indicator disconnected';
        connectionIndicator.innerHTML = '<i class="fas fa-wifi-slash me-1"></i>Disconnected';
        navbar.classList.remove('connection-active');
        navbar.classList.add('connection-lost');
        
        // Show connection warning in analysis tab
        showConnectionWarning(reason);
    }
}

function createConnectionIndicator() {
    const indicator = document.createElement('div');
    indicator.id = 'connectionIndicator';
    indicator.className = 'connection-indicator connected';
    indicator.innerHTML = '<i class="fas fa-wifi me-1"></i>Connected';
    
    // Add to navbar
    const navbarNav = document.querySelector('.navbar-nav');
    if (navbarNav) {
        const li = document.createElement('li');
        li.className = 'nav-item';
        li.appendChild(indicator);
        navbarNav.insertBefore(li, navbarNav.firstChild);
    }
    
    return indicator;
}

function updateReconnectionStatus(attemptNumber) {
    const remainingAttempts = MAX_RETRIES - attemptNumber;
    showNotification(`Attempting to reconnect... (${remainingAttempts} attempts remaining)`, 'warning', 3000);
    
    // Update connection indicator
    const connectionIndicator = document.getElementById('connectionIndicator');
    if (connectionIndicator) {
        connectionIndicator.className = 'connection-indicator reconnecting';
        connectionIndicator.innerHTML = `<i class="fas fa-sync fa-spin me-1"></i>Reconnecting... (${remainingAttempts})`;
    }
}

function updateReconnectionError(error) {
    console.log('Reconnection error details:', error);
    // Don't show notification for every reconnection error to avoid spam
}

function showDisconnectedNotification(title, message, type) {
    // Create a more prominent disconnected notification
    const notification = document.createElement('div');
    notification.className = `alert alert-${type} alert-dismissible fade show connection-alert`;
    notification.style.cssText = `
        position: fixed;
        top: 80px;
        left: 50%;
        transform: translateX(-50%);
        z-index: 1055;
        min-width: 400px;
        max-width: 600px;
        box-shadow: 0 4px 12px rgba(0,0,0,0.15);
        border-left: 4px solid ${type === 'danger' ? 'var(--danger)' : 'var(--warning)'};
    `;
    
    notification.innerHTML = `
        <div class="d-flex align-items-center">
            <i class="fas fa-${type === 'danger' ? 'exclamation-triangle' : 'wifi-slash'} fa-lg me-3"></i>
            <div class="flex-grow-1">
                <h6 class="alert-heading mb-1">${title}</h6>
                <p class="mb-0 small">${message}</p>
            </div>
            <div>
                <button type="button" class="btn btn-sm btn-outline-${type} me-2" onclick="reconnectSocket()">
                    <i class="fas fa-redo me-1"></i>Retry
                </button>
                <button type="button" class="btn btn-sm btn-${type}" onclick="location.reload()">
                    <i class="fas fa-refresh me-1"></i>Refresh
                </button>
                <button type="button" class="btn-close ms-2" onclick="dismissNotification(this)"></button>
            </div>
        </div>
    `;
    
    // Remove any existing connection alerts
    const existingAlerts = document.querySelectorAll('.connection-alert');
    existingAlerts.forEach(alert => alert.remove());
    
    document.body.appendChild(notification);
    
    // Auto-remove after longer duration for important connection issues
    const duration = type === 'danger' ? 15000 : 10000;
    setTimeout(() => {
        if (notification.parentNode) {
            dismissNotification(notification);
        }
    }, duration);
}

function showConnectionWarning(reason) {
    // Remove existing warnings
    const existingWarnings = document.querySelectorAll('.connection-warning');
    existingWarnings.forEach(warning => warning.remove());
    
    // Add warning to analysis tab
    const analysisTab = document.getElementById('analysis');
    if (analysisTab) {
        const warning = document.createElement('div');
        warning.className = 'alert alert-warning connection-warning animate__animated animate__fadeIn';
        warning.innerHTML = `
            <div class="d-flex align-items-center">
                <i class="fas fa-exclamation-triangle me-2"></i>
                <div class="flex-grow-1">
                    <strong>Connection Lost</strong>
                    <div class="small">Analysis features are unavailable while disconnected from the server.</div>
                    ${reason ? `<div class="small mt-1">Reason: ${reason}</div>` : ''}
                </div>
                <button class="btn btn-sm btn-outline-warning" onclick="reconnectSocket()">
                    <i class="fas fa-redo me-1"></i>Reconnect
                </button>
                <button type="button" class="btn-close ms-2" onclick="dismissNotification(this)"></button>
            </div>
        `;
        
        analysisTab.insertBefore(warning, analysisTab.firstChild);
    }
}

// Fixed dismiss notification function
function dismissNotification(element) {
    let notification;
    
    // Handle both button clicks and direct element calls
    if (element instanceof HTMLElement) {
        if (element.classList.contains('btn-close')) {
            notification = element.closest('.alert');
        } else {
            notification = element;
        }
    }
    
    if (notification) {
        // Add fade out animation
        notification.classList.add('animate__fadeOutUp');
        
        // Remove after animation completes
        setTimeout(() => {
            if (notification.parentNode) {
                notification.remove();
            }
        }, 500);
    }
}

function reconnectSocket() {
    console.log('Manual reconnection attempt...');
    showNotification('Attempting to reconnect...', 'info', 3000);
    
    if (socket) {
        socket.connect();
    } else {
        initializeSocket();
    }
}

function startConnectionMonitor() {
    // Monitor connection status periodically
    connectionMonitor = setInterval(() => {
        if (!isConnected && socket && !socket.connected) {
            // Try to reconnect if not connected
            if (connectionRetries < MAX_RETRIES) {
                console.log('Connection monitor: attempting reconnect...');
                reconnectSocket();
            }
        }
    }, 10000); // Check every 10 seconds
}

function stopConnectionMonitor() {
    if (connectionMonitor) {
        clearInterval(connectionMonitor);
        connectionMonitor = null;
    }
}

function initializeTheme() {
    // Check for saved theme or prefer OS theme
    const savedTheme = localStorage.getItem('theme');
    const osPrefersDark = window.matchMedia('(prefers-color-scheme: dark)').matches;
    
    if (savedTheme === 'dark' || (!savedTheme && osPrefersDark)) {
        enableDarkMode();
    } else {
        enableLightMode();
    }
}

function initializeAnimations() {
    // Initialize tooltips
    const tooltipTriggerList = [].slice.call(document.querySelectorAll('[data-bs-toggle="tooltip"]'));
    const tooltipList = tooltipTriggerList.map(function (tooltipTriggerEl) {
        return new bootstrap.Tooltip(tooltipTriggerEl);
    });
    
    // Add hover effects to quickstart options
    const quickstartOptions = document.querySelectorAll('.quickstart-option');
    quickstartOptions.forEach(option => {
        option.addEventListener('mouseenter', function() {
            this.style.transform = 'translateY(-5px)';
            this.style.boxShadow = '0 8px 16px rgba(0,0,0,0.2)';
        });
        
        option.addEventListener('mouseleave', function() {
            this.style.transform = 'translateY(0)';
            this.style.boxShadow = '';
        });
    });
    
    // Add animation to file upload areas on page load
    const uploadAreas = document.querySelectorAll('.file-upload-area');
    uploadAreas.forEach((area, index) => {
        setTimeout(() => {
            area.classList.add('pulse');
        }, index * 200);
    });
}

function setupEventListeners() {
    // PG parameter toggles
    const pgEnhancedCheckbox = document.getElementById('run_pg_enhanced');
    if (pgEnhancedCheckbox) {
        pgEnhancedCheckbox.addEventListener('change', function() {
            const paramsDiv = document.getElementById('enhancedPgParams');
            if (this.checked) {
                paramsDiv.style.display = 'block';
                paramsDiv.classList.add('bounce-in');
            } else {
                paramsDiv.style.display = 'none';
            }
        });
    }
    
    // Tab switching
    const analysisTab = document.getElementById('analysis-tab');
    if (analysisTab) {
        analysisTab.addEventListener('click', function() {
            validateInputFiles();
        });
    }
    
    // Session management
    const saveBtn = document.getElementById('saveSessionBtn');
    const loadBtn = document.getElementById('loadSessionBtn');
    if (saveBtn) saveBtn.addEventListener('click', saveSession);
    if (loadBtn) loadBtn.addEventListener('click', loadSession);
    
    // Theme toggle
    const themeToggle = document.getElementById('themeToggle');
    if (themeToggle) {
        themeToggle.addEventListener('click', toggleTheme);
    }
    
    // Form submission prevention
    const forms = document.querySelectorAll('form');
    forms.forEach(form => {
        form.addEventListener('submit', function(e) {
            e.preventDefault();
        });
    });
    
    // Window beforeunload - cleanup
    window.addEventListener('beforeunload', function() {
        stopConnectionMonitor();
        if (socket) {
            socket.close();
        }
    });
}

function toggleTheme() {
    if (darkMode) {
        enableLightMode();
    } else {
        enableDarkMode();
    }
}

function enableDarkMode() {
    document.documentElement.setAttribute('data-bs-theme', 'dark');
    document.getElementById('themeToggle').innerHTML = '<i class="fas fa-sun"></i>';
    darkMode = true;
    localStorage.setItem('theme', 'dark');
    
    // Add animation
    document.body.classList.add('fade-in');
    setTimeout(() => {
        document.body.classList.remove('fade-in');
    }, 500);
}

function enableLightMode() {
    document.documentElement.setAttribute('data-bs-theme', 'light');
    document.getElementById('themeToggle').innerHTML = '<i class="fas fa-moon"></i>';
    darkMode = false;
    localStorage.setItem('theme', 'light');
    
    // Add animation
    document.body.classList.add('fade-in');
    setTimeout(() => {
        document.body.classList.remove('fade-in');
    }, 500);
}

function setupFileUploads() {
    // Mixture file upload
    setupFileUpload('mixtureFile', 'mixtureUploadArea', 'mixtureFileInfo', function(file) {
        document.getElementById('qcMixtureBtn').style.display = 'block';
        updateFileStatus('mixture', 'uploaded');
        generateFileSummary(file, 'mixture');
    });
    
    // Suspect file upload
    setupFileUpload('suspectFile', 'suspectUploadArea', 'suspectFileInfo', function(file) {
        updateFileStatus('suspect', 'uploaded');
        generateFileSummary(file, 'suspect');
    });
    
    // Frequency file upload
    setupFileUpload('freqFile', 'freqUploadArea', 'freqFileInfo', function(file) {
        updateFileStatus('freq', 'uploaded');
        generateFileSummary(file, 'frequency');
    });
}

function setupFileUpload(inputId, areaId, infoId, callback = null) {
    const input = document.getElementById(inputId);
    const area = document.getElementById(areaId);
    const info = document.getElementById(infoId);
    
    if (!input || !area || !info) {
        console.error('File upload elements not found:', {inputId, areaId, infoId});
        return;
    }
    
    // Click area to trigger file input
    area.addEventListener('click', () => input.click());
    
    // File input change
    input.addEventListener('change', function(e) {
        if (this.files.length > 0) {
            const file = this.files[0];
            const fileSize = formatFileSize(file.size);
            info.innerHTML = `<i class="fas fa-check text-success me-1"></i> ${file.name} (${fileSize})`;
            area.style.borderColor = '#28a745';
            area.style.backgroundColor = 'rgba(40, 167, 69, 0.05)';
            
            // Add success animation
            area.classList.add('pulse');
            setTimeout(() => {
                area.classList.remove('pulse');
            }, 2000);
            
            if (callback) callback(file);
        }
    });
    
    // Drag and drop
    area.addEventListener('dragover', (e) => {
        e.preventDefault();
        area.classList.add('dragover');
    });
    
    area.addEventListener('dragleave', () => {
        area.classList.remove('dragover');
    });
    
    area.addEventListener('drop', (e) => {
        e.preventDefault();
        area.classList.remove('dragover');
        
        if (e.dataTransfer.files.length > 0) {
            input.files = e.dataTransfer.files;
            const event = new Event('change');
            input.dispatchEvent(event);
            
            // Add animation
            area.classList.add('tada');
            setTimeout(() => {
                area.classList.remove('tada');
            }, 1000);
        }
    });
}

// Generate file summary data
async function generateFileSummary(file, fileType) {
    try {
        const fileReader = new FileReader();
        
        fileReader.onload = function(e) {
            try {
                const content = e.target.result;
                let summary = {};
                
                switch(fileType) {
                    case 'mixture':
                        summary = parseMixtureFileSummary(content, file.name);
                        break;
                    case 'suspect':
                        summary = parseSuspectFileSummary(content, file.name);
                        break;
                    case 'frequency':
                        summary = parseFrequencyFileSummary(content, file.name);
                        break;
                }
                
                fileSummaries[fileType] = summary;
                updateDataSummaryDisplay();
                
                // Show summary notification
                showNotification(`${fileType.charAt(0).toUpperCase() + fileType.slice(1)} file analyzed: ${summary.lociCount || summary.entryCount} entries found`, 'success');
                
            } catch (error) {
                console.error(`Error parsing ${fileType} file:`, error);
                showNotification(`Could not analyze ${fileType} file structure`, 'warning');
            }
        };
        
        fileReader.onerror = function() {
            showNotification(`Error reading ${fileType} file`, 'danger');
        };
        
        // Read based on file type
        if (fileType === 'frequency') {
            fileReader.readAsText(file);
        } else {
            // For CSV/Excel, read as text for basic analysis
            if (file.name.endsWith('.csv')) {
                fileReader.readAsText(file);
            } else if (file.name.endsWith('.xlsx')) {
                // For Excel files, we'll just show basic info since parsing requires more complex logic
                fileSummaries[fileType] = {
                    fileName: file.name,
                    fileSize: formatFileSize(file.size),
                    fileType: 'Excel',
                    note: 'Full analysis available after processing'
                };
                updateDataSummaryDisplay();
            }
        }
        
    } catch (error) {
        console.error(`Error generating ${fileType} summary:`, error);
    }
}

function parseMixtureFileSummary(content, fileName) {
    const lines = content.split('\n').filter(line => line.trim());
    const headers = lines[0].split(',').map(h => h.trim());
    
    // Count data rows (excluding header)
    const dataRows = lines.slice(1).filter(line => {
        const cells = line.split(',');
        return cells.length >= 3 && cells[0].trim() && cells[1].trim();
    });
    
    // Extract basic statistics
    const loci = new Set();
    const alleles = new Set();
    let totalCoverage = 0;
    let coverageCount = 0;
    
    dataRows.forEach(line => {
        const cells = line.split(',');
        if (cells.length >= 6) {
            const locus = cells[1]?.trim();
            const allele = cells[2]?.trim();
            const coverage = parseFloat(cells[5]?.trim()) || 0;
            
            if (locus) loci.add(locus);
            if (allele) alleles.add(`${locus}-${allele}`);
            if (coverage > 0) {
                totalCoverage += coverage;
                coverageCount++;
            }
        }
    });
    
    return {
        fileName: fileName,
        fileType: 'Mixture Data',
        totalRows: dataRows.length,
        lociCount: loci.size,
        allelesCount: alleles.size,
        avgCoverage: coverageCount > 0 ? Math.round(totalCoverage / coverageCount) : 0,
        maxCoverage: Math.max(...dataRows.map(line => {
            const cells = line.split(',');
            return parseFloat(cells[5]?.trim()) || 0;
        })),
        lociList: Array.from(loci).slice(0, 5), // First 5 loci
        hasProportion: headers.some(h => h.toLowerCase().includes('proportion')),
        hasCoverage: headers.some(h => h.toLowerCase().includes('coverage'))
    };
}

function parseSuspectFileSummary(content, fileName) {
    const lines = content.split('\n').filter(line => line.trim());
    const headers = lines[0].split(',').map(h => h.trim());
    
    // Count data rows (excluding header)
    const dataRows = lines.slice(1).filter(line => {
        const cells = line.split(',');
        return cells.length >= 3 && cells[0].trim() && cells[1].trim();
    });
    
    // Extract basic statistics
    const loci = new Set();
    const alleles = new Set();
    
    dataRows.forEach(line => {
        const cells = line.split(',');
        if (cells.length >= 3) {
            const locus = cells[1]?.trim();
            const allele = cells[2]?.trim();
            
            if (locus) loci.add(locus);
            if (allele) alleles.add(`${locus}-${allele}`);
        }
    });
    
    return {
        fileName: fileName,
        fileType: 'Reference Data',
        totalRows: dataRows.length,
        lociCount: loci.size,
        allelesCount: alleles.size,
        lociList: Array.from(loci).slice(0, 5), // First 5 loci
        isComplete: dataRows.length >= 15, // Assuming complete profile has at least 15 loci
        sampleType: headers.some(h => h.toLowerCase().includes('type')) ? 'Structured' : 'Basic'
    };
}

function parseFrequencyFileSummary(content, fileName) {
    try {
        const data = JSON.parse(content);
        const loci = Object.keys(data);
        let totalAlleles = 0;
        let alleleExamples = [];
        
        loci.forEach(locus => {
            const alleles = Object.keys(data[locus]);
            totalAlleles += alleles.length;
            if (alleles.length > 0 && alleleExamples.length < 3) {
                alleleExamples.push(`${locus}: ${alleles[0]}`);
            }
        });
        
        return {
            fileName: fileName,
            fileType: 'Frequency Data',
            lociCount: loci.length,
            totalAlleles: totalAlleles,
            avgAllelesPerLocus: Math.round(totalAlleles / loci.length),
            population: data.population || 'Unknown',
            lociExamples: loci.slice(0, 3),
            alleleExamples: alleleExamples
        };
    } catch (error) {
        return {
            fileName: fileName,
            fileType: 'Frequency Data',
            error: 'Invalid JSON format',
            note: 'File could not be parsed as JSON'
        };
    }
}

function updateDataSummaryDisplay() {
    const summaryContainer = document.getElementById('dataSummary') || createDataSummaryContainer();
    
    let summaryHTML = '';
    
    // Mixture Data Summary
    if (fileSummaries.mixture) {
        const m = fileSummaries.mixture;
        summaryHTML += `
            <div class="col-md-4">
                <div class="card h-100 data-summary-card slide-in-left">
                    <div class="card-header bg-primary text-white d-flex justify-content-between align-items-center">
                        <span><i class="fas fa-vial me-2"></i>Mixture Data</span>
                        <span class="badge bg-light text-primary">${m.fileType}</span>
                    </div>
                    <div class="card-body">
                        <h6 class="card-title text-truncate" title="${m.fileName}">${m.fileName}</h6>
                        <div class="data-stats">
                            <div class="stat-item">
                                <i class="fas fa-layer-group me-2"></i>
                                <span class="stat-label">Loci:</span>
                                <span class="stat-value">${m.lociCount}</span>
                            </div>
                            <div class="stat-item">
                                <i class="fas fa-dna me-2"></i>
                                <span class="stat-label">Alleles:</span>
                                <span class="stat-value">${m.allelesCount}</span>
                            </div>
                            <div class="stat-item">
                                <i class="fas fa-chart-bar me-2"></i>
                                <span class="stat-label">Avg Coverage:</span>
                                <span class="stat-value">${m.avgCoverage}</span>
                            </div>
                            <div class="stat-item">
                                <i class="fas fa-list me-2"></i>
                                <span class="stat-label">Total Records:</span>
                                <span class="stat-value">${m.totalRows}</span>
                            </div>
                        </div>
                        ${m.lociList && m.lociList.length > 0 ? `
                            <div class="loci-preview mt-2">
                                <small class="text-muted">Sample Loci: ${m.lociList.join(', ')}${m.lociCount > 5 ? '...' : ''}</small>
                            </div>
                        ` : ''}
                    </div>
                </div>
            </div>
        `;
    } else {
        summaryHTML += `
            <div class="col-md-4">
                <div class="card h-100 data-summary-card">
                    <div class="card-header bg-secondary text-white">
                        <i class="fas fa-vial me-2"></i>Mixture Data
                    </div>
                    <div class="card-body text-center text-muted">
                        <i class="fas fa-cloud-upload-alt fa-2x mb-2"></i>
                        <p class="small">No mixture file uploaded</p>
                    </div>
                </div>
            </div>
        `;
    }
    
    // Suspect Data Summary
    if (fileSummaries.suspect) {
        const s = fileSummaries.suspect;
        summaryHTML += `
            <div class="col-md-4">
                <div class="card h-100 data-summary-card slide-in-left" style="animation-delay: 0.1s">
                    <div class="card-header bg-success text-white d-flex justify-content-between align-items-center">
                        <span><i class="fas fa-user-circle me-2"></i>Reference Data</span>
                        <span class="badge bg-light text-success">${s.fileType}</span>
                    </div>
                    <div class="card-body">
                        <h6 class="card-title text-truncate" title="${s.fileName}">${s.fileName}</h6>
                        <div class="data-stats">
                            <div class="stat-item">
                                <i class="fas fa-layer-group me-2"></i>
                                <span class="stat-label">Loci:</span>
                                <span class="stat-value">${s.lociCount}</span>
                            </div>
                            <div class="stat-item">
                                <i class="fas fa-dna me-2"></i>
                                <span class="stat-label">Alleles:</span>
                                <span class="stat-value">${s.allelesCount}</span>
                            </div>
                            <div class="stat-item">
                                <i class="fas fa-check-circle me-2"></i>
                                <span class="stat-label">Profile:</span>
                                <span class="stat-value ${s.isComplete ? 'text-success' : 'text-warning'}">
                                    ${s.isComplete ? 'Complete' : 'Partial'}
                                </span>
                            </div>
                            <div class="stat-item">
                                <i class="fas fa-database me-2"></i>
                                <span class="stat-label">Format:</span>
                                <span class="stat-value">${s.sampleType}</span>
                            </div>
                        </div>
                        ${s.lociList && s.lociList.length > 0 ? `
                            <div class="loci-preview mt-2">
                                <small class="text-muted">Sample Loci: ${s.lociList.join(', ')}${s.lociCount > 5 ? '...' : ''}</small>
                            </div>
                        ` : ''}
                    </div>
                </div>
            </div>
        `;
    } else {
        summaryHTML += `
            <div class="col-md-4">
                <div class="card h-100 data-summary-card">
                    <div class="card-header bg-secondary text-white">
                        <i class="fas fa-user-circle me-2"></i>Reference Data
                    </div>
                    <div class="card-body text-center text-muted">
                        <i class="fas fa-user-slash fa-2x mb-2"></i>
                        <p class="small">No reference file uploaded</p>
                    </div>
                </div>
            </div>
        `;
    }
    
    // Frequency Data Summary
    if (fileSummaries.frequency) {
        const f = fileSummaries.frequency;
        summaryHTML += `
            <div class="col-md-4">
                <div class="card h-100 data-summary-card slide-in-left" style="animation-delay: 0.2s">
                    <div class="card-header bg-warning text-dark d-flex justify-content-between align-items-center">
                        <span><i class="fas fa-chart-line me-2"></i>Frequency Data</span>
                        <span class="badge bg-light text-warning">${f.fileType}</span>
                    </div>
                    <div class="card-body">
                        <h6 class="card-title text-truncate" title="${f.fileName}">${f.fileName}</h6>
                        ${f.error ? `
                            <div class="alert alert-danger small mb-2">
                                <i class="fas fa-exclamation-triangle me-1"></i> ${f.error}
                            </div>
                            <p class="small text-muted mb-0">${f.note}</p>
                        ` : `
                            <div class="data-stats">
                                <div class="stat-item">
                                    <i class="fas fa-layer-group me-2"></i>
                                    <span class="stat-label">Loci:</span>
                                    <span class="stat-value">${f.lociCount}</span>
                                </div>
                                <div class="stat-item">
                                    <i class="fas fa-dna me-2"></i>
                                    <span class="stat-label">Total Alleles:</span>
                                    <span class="stat-value">${f.totalAlleles}</span>
                                </div>
                                <div class="stat-item">
                                    <i class="fas fa-calculator me-2"></i>
                                    <span class="stat-label">Avg/Locus:</span>
                                    <span class="stat-value">${f.avgAllelesPerLocus}</span>
                                </div>
                                <div class="stat-item">
                                    <i class="fas fa-users me-2"></i>
                                    <span class="stat-label">Population:</span>
                                    <span class="stat-value">${f.population}</span>
                                </div>
                            </div>
                            ${f.lociExamples && f.lociExamples.length > 0 ? `
                                <div class="loci-preview mt-2">
                                    <small class="text-muted">Sample Loci: ${f.lociExamples.join(', ')}${f.lociCount > 3 ? '...' : ''}</small>
                                </div>
                            ` : ''}
                        `}
                    </div>
                </div>
            </div>
        `;
    } else {
        summaryHTML += `
            <div class="col-md-4">
                <div class="card h-100 data-summary-card">
                    <div class="card-header bg-secondary text-white">
                        <i class="fas fa-chart-line me-2"></i>Frequency Data
                    </div>
                    <div class="card-body text-center text-muted">
                        <i class="fas fa-chart-area fa-2x mb-2"></i>
                        <p class="small">No frequency file uploaded</p>
                    </div>
                </div>
            </div>
        `;
    }
    
    summaryContainer.innerHTML = summaryHTML;
}

// Add these functions to app.js

// Toggle Grid PG parameters
function toggleGridPgParams() {
    const gridPgParams = document.getElementById('gridPgParams');
    if (document.getElementById('run_grid_pg').checked) {
        gridPgParams.style.display = 'block';
        gridPgParams.classList.add('bounce-in');
    } else {
        gridPgParams.style.display = 'none';
    }
}

// Parse comma-separated values for Grid PG
function parseGridValues(valueString) {
    return valueString.split(',').map(v => parseFloat(v.trim())).filter(v => !isNaN(v));
}

// Enhanced showResults function with PG displays
function showResults() {
    // ... existing code ...
    
    // Show PG results if available
    if (currentResults && currentResults.pg_enhanced) {
        displayEnhancedPgResults(currentResults.pg_enhanced);
    }
    
    if (currentResults && currentResults.grid_pg) {
        displayGridPgResults(currentResults.grid_pg);
    }
    
    // Generate MCMC plots
    generateMcmcPlots();
}

// Display Enhanced PG results
function displayEnhancedPgResults(pgResults) {
    const pgEnhancedResults = document.getElementById('pgEnhancedResults');
    pgEnhancedResults.style.display = 'block';
    
    // Display weights
    const weightsDiv = document.getElementById('pgWeights');
    if (pgResults.weights_mean) {
        weightsDiv.innerHTML = pgResults.weights_mean.map((w, i) => 
            `<div class="mb-1">Contributor ${i+1}: ${w.toFixed(3)}</div>`
        ).join('');
    }
    
    // Display parameters
    const paramsDiv = document.getElementById('pgParameters');
    if (pgResults.trace) {
        paramsDiv.innerHTML = `
            <div class="mb-1">Scale (s): ${pgResults.trace.s_ci.q50?.toFixed(3) || 'N/A'}</div>
            <div class="mb-1">Dropout (d): ${pgResults.trace.d_ci.q50?.toFixed(3) || 'N/A'}</div>
            <div class="mb-1">Drop-in (r_in): ${pgResults.trace.r_in_ci.q50?.toFixed(3) || 'N/A'}</div>
            <div class="mb-1">Stutter (ρ): ${pgResults.trace.rho_ci.q50?.toFixed(3) || 'N/A'}</div>
            <div class="mb-1">Degradation (δ): ${pgResults.trace.delta_ci.q50?.toFixed(3) || 'N/A'}</div>
        `;
    }
    
    // Display posterior genotypes
    const genotypesDiv = document.getElementById('pgPosteriorGenotypes');
    if (pgResults.posterior_genotypes) {
        genotypesDiv.innerHTML = `
            <h6 class="mt-3">Posterior Genotypes</h6>
            <div class="table-responsive">
                <table class="table table-sm">
                    <thead>
                        <tr>
                            <th>Locus</th>
                            <th>Allele 1</th>
                            <th>Allele 2</th>
                        </tr>
                    </thead>
                    <tbody>
                        ${Object.entries(pgResults.posterior_genotypes).map(([locus, alleles]) => `
                            <tr>
                                <td>${locus}</td>
                                <td>${alleles[0]}</td>
                                <td>${alleles[1]}</td>
                            </tr>
                        `).join('')}
                    </tbody>
                </table>
            </div>
        `;
    }
}

// Display Grid PG results
function displayGridPgResults(gridResults) {
    const gridPgResults = document.getElementById('gridPgResults');
    gridPgResults.style.display = 'block';
    
    const locusSelect = document.getElementById('gridLocusSelect');
    locusSelect.innerHTML = Object.keys(gridResults).map(locus => 
        `<option value="${locus}">${locus}</option>`
    ).join('');
    
    // Display first locus by default
    if (Object.keys(gridResults).length > 0) {
        displayGridPgTable(gridResults[Object.keys(gridResults)[0]]);
    }
    
    // Update table when locus selection changes
    locusSelect.addEventListener('change', function() {
        displayGridPgTable(gridResults[this.value]);
    });
}

function displayGridPgTable(locusResults) {
    const tbody = document.querySelector('#gridPgTable tbody');
    if (!locusResults || !Array.isArray(locusResults)) {
        tbody.innerHTML = '<tr><td colspan="6" class="text-center">No grid results available</td></tr>';
        return;
    }
    
    // Sort by posterior probability (descending)
    const sortedResults = locusResults.sort((a, b) => b.posterior - a.posterior).slice(0, 20);
    
    tbody.innerHTML = sortedResults.map(result => `
        <tr>
            <td>${result.rho?.toFixed(3)}</td>
            <td>${result.d?.toFixed(3)}</td>
            <td>${result.r_in?.toFixed(3)}</td>
            <td>${result.delta?.toFixed(3)}</td>
            <td>${result.loglik?.toFixed(2)}</td>
            <td>${result.posterior?.toFixed(6)}</td>
        </tr>
    `).join('');
}

// Generate MCMC plots
function generateMcmcPlots() {
    if (!currentResults || !currentResults.pg_enhanced) return;
    
    const pgPlotsRow = document.getElementById('pgPlotsRow');
    pgPlotsRow.innerHTML = '';
    
    const trace = currentResults.pg_enhanced.trace;
    if (!trace) return;
    
    const plotTypes = [
        { key: 's_mean', title: 'Scale (s) Trace' },
        { key: 'd_mean', title: 'Dropout (d) Trace' },
        { key: 'r_in_mean', title: 'Drop-in (r_in) Trace' },
        { key: 'rho_mean', title: 'Stutter (ρ) Trace' },
        { key: 'delta_mean', title: 'Degradation (δ) Trace' }
    ];
    
    plotTypes.forEach((plotType, index) => {
        if (trace[plotType.key] && trace[plotType.key].length > 0) {
            const col = document.createElement('div');
            col.className = 'col-md-6';
            col.innerHTML = `
                <div class="plot-container slide-in-left" style="animation-delay: ${index * 0.1}s">
                    <h6><i class="fas fa-chart-line me-2"></i>${plotType.title}</h6>
                    <div style="width: 100%; height: 250px; background: var(--card-bg); display: flex; justify-content: center; align-items: center; border-radius: 6px;">
                        <canvas id="${plotType.key}Canvas" width="450" height="230"></canvas>
                    </div>
                </div>
            `;
            pgPlotsRow.appendChild(col);
            
            // Generate the plot
            setTimeout(() => generateTracePlot(plotType.key, trace[plotType.key]), 100);
        }
    });
}

function generateTracePlot(canvasId, data) {
    const canvas = document.getElementById(canvasId + 'Canvas');
    if (!canvas) return;
    
    const ctx = canvas.getContext('2d');
    const width = canvas.width;
    const height = canvas.height;
    
    // Clear canvas
    ctx.clearRect(0, 0, width, height);
    
    // Draw axes
    ctx.strokeStyle = getComputedStyle(document.documentElement).getPropertyValue('--dark');
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(40, 20);
    ctx.lineTo(40, height - 20);
    ctx.lineTo(width - 20, height - 20);
    ctx.stroke();
    
    // Draw data
    if (data.length === 0) return;
    
    const maxVal = Math.max(...data);
    const minVal = Math.min(...data);
    const range = maxVal - minVal || 1;
    
    ctx.strokeStyle = getComputedStyle(document.documentElement).getPropertyValue('--primary');
    ctx.lineWidth = 2;
    ctx.beginPath();
    
    data.forEach((value, index) => {
        const x = 40 + (index / (data.length - 1)) * (width - 60);
        const y = height - 20 - ((value - minVal) / range) * (height - 40);
        
        if (index === 0) {
            ctx.moveTo(x, y);
        } else {
            ctx.lineTo(x, y);
        }
    });
    
    ctx.stroke();
    
    // Add labels
    ctx.fillStyle = getComputedStyle(document.documentElement).getPropertyValue('--dark');
    ctx.font = '12px Arial';
    ctx.fillText('Iteration', width / 2, height - 5);
    ctx.save();
    ctx.translate(10, height / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.fillText('Value', 0, 0);
    ctx.restore();
}

// Enhanced runAnalysis function with Grid PG parameters
function runAnalysis() {
    // ... existing code until parameters collection ...
    
    // Collect Grid PG parameters if enabled
    if (document.getElementById('run_grid_pg').checked) {
        formData.append('grid_rho', JSON.stringify(
            parseGridValues(document.getElementById('grid_rho').value)
        ));
        formData.append('grid_d', JSON.stringify(
            parseGridValues(document.getElementById('grid_d').value)
        ));
        formData.append('grid_rin', JSON.stringify(
            parseGridValues(document.getElementById('grid_rin').value)
        ));
        formData.append('grid_delta', JSON.stringify(
            parseGridValues(document.getElementById('grid_delta').value)
        ));
    }
    
    // ... rest of existing runAnalysis code ...
}

// Enhanced download functions
async function generateReport() {
    if (!currentResults) {
        showNotification('No analysis results available to generate report', 'warning');
        return;
    }
    
    try {
        showNotification('Generating PDF report...', 'info');
        
        const response = await fetch('/api/report', {
            method: 'POST',
            headers: {
                'Content-Type': 'application/json',
            },
            body: JSON.stringify({
                results: currentResults
            })
        });
        
        if (!response.ok) {
            throw new Error('Failed to generate report');
        }
        
        const blob = await response.blob();
        const url = window.URL.createObjectURL(blob);
        const a = document.createElement('a');
        a.href = url;
        a.download = 'DNA_Mixture_Analysis_Report.pdf';
        document.body.appendChild(a);
        a.click();
        window.URL.revokeObjectURL(url);
        document.body.removeChild(a);
        
        showNotification('PDF report generated successfully', 'success');
    } catch (error) {
        console.error('Report generation error:', error);
        showNotification('Failed to generate PDF report: ' + error.message, 'danger');
    }
}

async function exportToXlsx() {
    if (!currentMixtureData || currentMixtureData.length === 0) {
        showNotification('No mixture data available to export', 'warning');
        return;
    }
    
    try {
        showNotification('Exporting to Excel...', 'info');
        
        const response = await fetch('/api/export-xlsx', {
            method: 'POST',
            headers: {
                'Content-Type': 'application/json',
            },
            body: JSON.stringify({
                table: currentMixtureData
            })
        });
        
        if (!response.ok) {
            throw new Error('Failed to export to Excel');
        }
        
        const blob = await response.blob();
        const url = window.URL.createObjectURL(blob);
        const a = document.createElement('a');
        a.href = url;
        a.download = 'Mixture_Data_Export.xlsx';
        document.body.appendChild(a);
        a.click();
        window.URL.revokeObjectURL(url);
        document.body.removeChild(a);
        
        showNotification('Excel export completed successfully', 'success');
    } catch (error) {
        console.error('Excel export error:', error);
        showNotification('Failed to export to Excel: ' + error.message, 'danger');
    }
}

async function deconvolute() {
    if (!currentMixtureData || currentMixtureData.length === 0) {
        showNotification('No mixture data available for deconvolution', 'warning');
        return;
    }
    
    try {
        showNotification('Running deconvolution analysis...', 'info');
        
        const response = await fetch('/api/deconvolution', {
            method: 'POST',
            headers: {
                'Content-Type': 'application/json',
            },
            body: JSON.stringify({
                table: currentMixtureData
            })
        });
        
        if (!response.ok) {
            throw new Error('Failed to run deconvolution');
        }
        
        const result = await response.json();
        
        if (result.error) {
            throw new Error(result.error);
        }
        
        // Display deconvolution results
        displayDeconvolutionResults(result.deconvolution);
        showNotification('Deconvolution completed successfully', 'success');
    } catch (error) {
        console.error('Deconvolution error:', error);
        showNotification('Failed to run deconvolution: ' + error.message, 'danger');
    }
}

function displayDeconvolutionResults(deconvResults) {
    // Create or show a modal with deconvolution results
    let modal = document.getElementById('deconvolutionModal');
    if (!modal) {
        modal = document.createElement('div');
        modal.className = 'modal fade';
        modal.id = 'deconvolutionModal';
        modal.innerHTML = `
            <div class="modal-dialog modal-lg">
                <div class="modal-content">
                    <div class="modal-header">
                        <h5 class="modal-title">
                            <i class="fas fa-code-branch me-2"></i>Deconvolution Results
                        </h5>
                        <button type="button" class="btn-close" data-bs-dismiss="modal"></button>
                    </div>
                    <div class="modal-body">
                        <div class="table-responsive">
                            <table class="table table-striped table-sm" id="deconvolutionTable">
                                <thead>
                                    <tr>
                                        <th>Locus</th>
                                        <th>Allele</th>
                                        <th>Coverage</th>
                                    </tr>
                                </thead>
                                <tbody></tbody>
                            </table>
                        </div>
                    </div>
                </div>
            </div>
        `;
        document.body.appendChild(modal);
    }
    
    const tbody = modal.querySelector('#deconvolutionTable tbody');
    tbody.innerHTML = deconvResults.map(item => `
        <tr>
            <td>${item.Locus}</td>
            <td>${item.Allele}</td>
            <td>${item.Coverage}</td>
        </tr>
    `).join('');
    
    // Show the modal
    const bsModal = new bootstrap.Modal(modal);
    bsModal.show();
}

// Update setupEventListeners to include Grid PG toggle
function setupEventListeners() {
    // ... existing event listeners ...
    
    // Grid PG toggle
    const runGridPgCheckbox = document.getElementById('run_grid_pg');
    if (runGridPgCheckbox) {
        runGridPgCheckbox.addEventListener('change', toggleGridPgParams);
    }
}

// Initialize Grid PG params on load
function initializeAnimations() {
    // ... existing initialization code ...
    
    // Initialize Grid PG params visibility
    toggleGridPgParams();
}

function createDataSummaryContainer() {
    // Find or create the data summary section
    let summarySection = document.getElementById('dataSummarySection');
    if (!summarySection) {
        summarySection = document.createElement('div');
        summarySection.id = 'dataSummarySection';
        summarySection.className = 'row mt-4';
        summarySection.innerHTML = `
            <div class="col-12">
                <div class="card">
                    <div class="card-header d-flex justify-content-between align-items-center">
                        <span><i class="fas fa-chart-pie me-2"></i>Data Summary</span>
                        <button class="btn btn-sm btn-outline-secondary" onclick="toggleDataSummary()">
                            <i class="fas fa-expand-arrows-alt"></i>
                        </button>
                    </div>
                    <div class="card-body">
                        <div class="row" id="dataSummary">
                            <!-- Data summary will be inserted here -->
                        </div>
                    </div>
                </div>
            </div>
        `;
        
        // Insert after file upload cards
        const inputTab = document.getElementById('input');
        const fileUploadRow = inputTab.querySelector('.row:first-child');
        if (fileUploadRow) {
            fileUploadRow.parentNode.insertBefore(summarySection, fileUploadRow.nextSibling);
        }
    }
    
    return document.getElementById('dataSummary');
}

function toggleDataSummary() {
    const dataSummary = document.getElementById('dataSummary');
    if (dataSummary) {
        dataSummary.classList.toggle('expanded');
    }
}

function updateFileStatus(type, status) {
    const statusElement = document.getElementById(`${type}Status`);
    const indicator = document.getElementById(`${type}QcIndicator`);
    
    if (!statusElement || !indicator) return;
    
    switch(status) {
        case 'uploaded':
            statusElement.textContent = 'Uploaded';
            statusElement.className = 'badge bg-success';
            indicator.className = 'qc-indicator qc-pass';
            break;
        case 'error':
            statusElement.textContent = 'Error';
            statusElement.className = 'badge bg-danger';
            indicator.className = 'qc-indicator qc-fail';
            break;
        default:
            statusElement.textContent = 'Not Uploaded';
            statusElement.className = 'badge bg-secondary';
            indicator.className = 'qc-indicator';
    }
}

// ... (rest of the existing functions remain the same)

// Enhanced showNotification function with fixed dismiss
function showNotification(message, type = 'info', duration = null) {
    // Remove any existing notifications of the same type if needed
    const existingAlerts = document.querySelectorAll('.alert-toast');
    existingAlerts.forEach(alert => {
        if (alert.parentNode) {
            alert.parentNode.removeChild(alert);
        }
    });
    
    const alert = document.createElement('div');
    alert.className = `alert alert-${type} alert-dismissible fade show alert-toast position-fixed`;
    alert.style.cssText = `
        top: 20px; 
        right: 20px; 
        z-index: 1060; 
        min-width: 300px; 
        max-width: 500px;
        box-shadow: 0 4px 6px rgba(0,0,0,0.1);
    `;
    
    const icon = {
        'success': 'fa-check-circle',
        'danger': 'fa-exclamation-circle',
        'warning': 'fa-exclamation-triangle',
        'info': 'fa-info-circle'
    }[type] || 'fa-info-circle';
    
    alert.innerHTML = `
        <i class="fas ${icon} me-2"></i>
        ${escapeHtml(message)}
        <button type="button" class="btn-close btn-sm" onclick="dismissNotification(this)"></button>
    `;
    
    document.body.appendChild(alert);
    
    // Add entrance animation
    alert.classList.add('slide-in-right');
    
    // Auto-remove after specified duration or default
    const autoRemoveDuration = duration || (type === 'success' || type === 'info' ? 5000 : 10000);
    setTimeout(() => {
        if (alert.parentNode) {
            dismissNotification(alert);
        }
    }, autoRemoveDuration);
}

// Utility functions
function formatFileSize(bytes) {
    if (bytes === 0) return '0 Bytes';
    const k = 1024;
    const sizes = ['Bytes', 'KB', 'MB', 'GB'];
    const i = Math.floor(Math.log(bytes) / Math.log(k));
    return parseFloat((bytes / Math.pow(k, i)).toFixed(2)) + ' ' + sizes[i];
}

function escapeHtml(unsafe) {
    if (typeof unsafe !== 'string') return unsafe;
    return unsafe
        .replace(/&/g, "&amp;")
        .replace(/</g, "&lt;")
        .replace(/>/g, "&gt;")
        .replace(/"/g, "&quot;")
        .replace(/'/g, "&#039;");
}

// Export functions for global access
window.runAnalysis = runAnalysis;
window.resetAnalysis = resetAnalysis;
window.generateReport = generateReport;
window.exportToXlsx = exportToXlsx;
window.deconvolute = deconvolute;
window.qcMixtureFile = qcMixtureFile;
window.reconnectSocket = reconnectSocket;
window.dismissNotification = dismissNotification;
window.toggleDataSummary = toggleDataSummary;
