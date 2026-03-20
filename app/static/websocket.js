// Enhanced WebSocket Manager with Real-time Updates
class WebSocketManager {
    constructor() {
        this.socket = null;
        this.isConnected = false;
        this.reconnectAttempts = 0;
        this.maxReconnectAttempts = 10;
        this.reconnectDelay = 1000;
        this.heartbeatInterval = null;
        
        this.init();
    }
    
    init() {
        this.connect();
        this.setupEventListeners();
    }
    
    connect() {
        try {
            console.log('🔗 Connecting to server...');
            this.socket = io({
                reconnection: true,
                reconnectionAttempts: this.maxReconnectAttempts,
                reconnectionDelay: this.reconnectDelay,
                timeout: 10000
            });
            
            this.setupSocketEvents();
            
        } catch (error) {
            console.error('WebSocket connection failed:', error);
            this.attemptReconnect();
        }
    }
    
    setupSocketEvents() {
        this.socket.on('connect', () => {
            console.log('✅ WebSocket connected');
            this.isConnected = true;
            this.reconnectAttempts = 0;
            this.onConnected();
            this.startHeartbeat();
        });
        
        this.socket.on('disconnect', (reason) => {
            console.log('❌ WebSocket disconnected:', reason);
            this.isConnected = false;
            this.onDisconnected();
            this.stopHeartbeat();
            
            if (reason !== 'io client disconnect') {
                this.attemptReconnect();
            }
        });
        
        this.socket.on('progress', (data) => {
            this.handleProgress(data);
        });
        
        this.socket.on('analysis_complete', (data) => {
            this.handleAnalysisComplete(data);
        });
        
        this.socket.on('error', (error) => {
            console.error('WebSocket error:', error);
            this.handleError(error);
        });
        
        this.socket.on('reconnect_attempt', (attempt) => {
            console.log(`🔄 Reconnection attempt ${attempt}/${this.maxReconnectAttempts}`);
        });
        
        this.socket.on('reconnect_failed', () => {
            console.error('💥 Max reconnection attempts reached');
            this.showConnectionError();
        });
    }
    
    setupEventListeners() {
        // Handle page visibility changes
        document.addEventListener('visibilitychange', () => {
            if (document.hidden) {
                this.onPageHidden();
            } else {
                this.onPageVisible();
            }
        });
        
        // Handle online/offline events
        window.addEventListener('online', () => {
            console.log('🌐 Browser came online');
            if (!this.isConnected) {
                this.connect();
            }
        });
        
        window.addEventListener('offline', () => {
            console.log('📵 Browser went offline');
            this.showConnectionStatus('offline');
        });
    }
    
    handleProgress(data) {
        console.log('📊 Progress update:', data);
        
        // Update progress bar
        if (window.updateProgress) {
            window.updateProgress(data.progress, data.message, data.submessage);
        }
        
        // Update loading overlay if visible
        const loadingOverlay = document.getElementById('loading-overlay');
        if (loadingOverlay && !loadingOverlay.classList.contains('d-none')) {
            const loadingText = loadingOverlay.querySelector('.loading-text');
            const loadingSubtext = document.getElementById('loading-subtext');
            
            if (loadingText && data.message) {
                loadingText.textContent = data.message;
            }
            if (loadingSubtext && data.submessage) {
                loadingSubtext.textContent = data.submessage;
            }
        }
        
        // Show progress toast for major milestones
        if (data.progress % 25 === 0 || data.progress === 100) {
            this.showProgressToast(data);
        }
    }
    
    handleAnalysisComplete(data) {
        console.log('🎉 Analysis complete:', data);
        showToast('Analysis completed successfully!', 'success');
        
        // Hide loading overlay
        const loadingOverlay = document.getElementById('loading-overlay');
        if (loadingOverlay) {
            loadingOverlay.classList.add('d-none');
        }
        
        // Store results and navigate to results page
        window.currentResults = data.results;
        
        // Update UI with results
        if (window.updateQuickResults) {
            window.updateQuickResults(data.results);
        }
        
        // Navigate to results page
        const resultsNav = document.querySelector('[data-target="step-results"]');
        if (resultsNav) {
            resultsNav.click();
        }
    }
    
    showProgressToast(data) {
        const messages = {
            25: '📊 Processing mixture data...',
            50: '🔬 Running statistical analysis...',
            75: '📈 Generating results and visualizations...',
            100: '✅ Analysis complete!'
        };
        
        const message = messages[data.progress] || `${data.progress}% complete`;
        showToast(message, 'info');
    }
    
    onConnected() {
        this.showConnectionStatus('connected');
        showToast('Connected to analysis server', 'success');
    }
    
    onDisconnected() {
        this.showConnectionStatus('disconnected');
    }
    
    onPageHidden() {
        console.log('📄 Page hidden - reducing connection priority');
        // Could reduce heartbeat frequency here
    }
    
    onPageVisible() {
        console.log('📄 Page visible - ensuring connection');
        if (!this.isConnected) {
            this.connect();
        }
    }
    
    attemptReconnect() {
        if (this.reconnectAttempts < this.maxReconnectAttempts) {
            this.reconnectAttempts++;
            const delay = this.reconnectDelay * Math.min(this.reconnectAttempts, 5);
            
            console.log(`🔄 Reconnecting in ${delay}ms... (${this.reconnectAttempts}/${this.maxReconnectAttempts})`);
            
            setTimeout(() => {
                this.connect();
            }, delay);
        }
    }
    
    startHeartbeat() {
        this.heartbeatInterval = setInterval(() => {
            if (this.isConnected) {
                this.socket.emit('heartbeat', { timestamp: Date.now() });
            }
        }, 30000); // Every 30 seconds
    }
    
    stopHeartbeat() {
        if (this.heartbeatInterval) {
            clearInterval(this.heartbeatInterval);
            this.heartbeatInterval = null;
        }
    }
    
    showConnectionStatus(status) {
        const statusIndicators = {
            'connected': { text: '🟢 Connected', class: 'status-success' },
            'disconnected': { text: '🔴 Disconnected', class: 'status-error' },
            'error': { text: '🔴 Connection Error', class: 'status-error' },
            'offline': { text: '📵 Offline', class: 'status-warning' }
        };
        
        const statusInfo = statusIndicators[status];
        if (statusInfo) {
            // You could add a status indicator to the UI here
            console.log('Connection status:', statusInfo.text);
        }
    }
    
    handleError(error) {
        console.error('WebSocket error:', error);
        this.showConnectionStatus('error');
        
        // Show error toast for significant errors
        if (error.message && !error.message.includes('heartbeat')) {
            showToast(`Connection error: ${error.message}`, 'error');
        }
    }
    
    showConnectionError() {
        showToast(
            'Unable to connect to the analysis server. Please check your connection and refresh the page.', 
            'error'
        );
    }
    
    // Public method to send events
    emit(event, data) {
        if (this.isConnected && this.socket) {
            this.socket.emit(event, data);
        } else {
            console.warn('Cannot emit event - WebSocket not connected');
            // Optionally queue events for when connection is restored
        }
    }
    
    // Public method to disconnect
    disconnect() {
        if (this.socket) {
            this.socket.disconnect();
            this.isConnected = false;
            this.stopHeartbeat();
        }
    }
}

// Initialize WebSocket manager when page loads
let wsManager;

document.addEventListener('DOMContentLoaded', function() {
    wsManager = new WebSocketManager();
});

// Export for use in other modules
if (typeof module !== 'undefined' && module.exports) {
    module.exports = WebSocketManager;
}